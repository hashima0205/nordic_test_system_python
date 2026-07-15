using ModelingToolkit
using ModelingToolkit: @component, t_nounits as t, D_nounits as Dt
using ModelingToolkitStandardLibrary.Blocks
using IfElse
using PowerDynamics
using NetworkDynamics

# Include Luis's models
include("building_blocks.jl")
include("PowDyn_AVR.jl")
include("PowDyn_Gov.jl")
include("PowDyn_HydroTurbine.jl")

# Include base system definitions
include("nordic_test_system.jl")

"""
Return the derivative used by a limited integrator.

This mirrors the relevant `limstate_const` behavior: when the state is at a
limit, only derivatives pushing it back inside the admissible range are allowed.
"""
limited_integrator_derivative(x, dx, xmin, xmax) =
    ifelse(x >= xmax, min(0.0, dx),
           ifelse(x <= xmin, max(0.0, dx), dx))

"""
LTCTransformer: ModelingToolkit component for a Load Tap Changer transformer.
Models the continuous approximation of the secondary voltage deadband regulation.
Regulates the 'src' (low-voltage load) terminal by adjusting the 'dst' (high-voltage) tap ratio m.
"""
@component function LTCTransformer(; name, R=0.0, X=0.1, Vref=1.0, db=0.015, T=30.0, m0=1.0, m_min=1/1.20, m_max=1/0.88, defaults...)
    @named src = Terminal()
    @named dst = Terminal()
    
    @parameters begin
        R_p = R
        X_p = X
        Vref_p = Vref
        db_p = db
        T_p = T
        m_min_p = m_min
        m_max_p = m_max
    end
    
    vars = @variables begin
        m(t) = m0
        dm(t) = 0.0
        Vsrc(t)
    end
    
    # Calculate admittance Y = 1/(R + jX) = G_y + jB_y
    den = R_p^2 + X_p^2
    G_y = R_p / den
    B_y = -X_p / den
    
    # Voltage difference across the transformer branch (taking m ratio on dst terminal)
    dV_r = src.u_r - m * dst.u_r
    dV_i = src.u_i - m * dst.u_i
    
    # Admittance current calculations
    imid_r = dV_r * G_y - dV_i * B_y
    imid_i = dV_r * B_y + dV_i * G_y
    
    eqs = [
        # Regulating the 'src' (low-voltage load bus) terminal voltage magnitude
        Vsrc ~ sqrt(src.u_r^2 + src.u_i^2 + 1e-9)
        
        # Deadband integral control on src voltage, driving m (which is 1/n)
        # Delay LTC action until t >= 32.0s to match the PDF timeline (30s delay after fault at t = 2.0s)
        dm ~ ifelse(t < 32.0, 0.0,
                    ifelse(Vsrc < Vref_p - db_p, (Vref_p - Vsrc) / T_p,
                           ifelse(Vsrc > Vref_p + db_p, (Vref_p - Vsrc) / T_p, 0.0)))
                    
        # Tap limiters (stops tapping when reaching min/max limits)
        Differential(t)(m) ~ ifelse(m >= m_max_p, min(0.0, dm),
                                    ifelse(m <= m_min_p, max(0.0, dm), dm))
                                    
        # Terminal currents
        src.i_r ~ -imid_r
        src.i_i ~ -imid_i
        dst.i_r ~ imid_r * m
        dst.i_i ~ imid_i * m
    ]
    
    sys = System(eqs, t; name, systems=[src, dst])
    set_mtk_defaults!(sys, defaults)
    return sys
end

"""
NordicAVRWithOEL: Custom ModelingToolkit AVR type I controller coupled with a takeover
Overexcitation Limiter (OEL) model as defined in the IEEE PES-TR19 Nordic test system.
"""
@component function NordicAVRWithOEL(; name,
    Vref_init=1.0, ilim_fd=1.8991, f=0.0, r=1.0, L1=-11.0, G=70.0,
    Ta=10.0, Tb=20.0, L2=4.0, Texc=0.1,
    Kp=0.0, Tw=15.0, T1=0.20, T2=0.010, T3=0.20, T4=0.010, C=0.1,
    defaults...)
    
    @named v_mag = RealInput()
    @named i_fd = RealInput()
    @named w = RealInput()
    @named vf = RealOutput()
    
    @parameters begin
        ilim_fd_p = ilim_fd
        f_p = f
        r_p = r
        L1_p = L1
        G_p = G
        Ta_p = Ta
        Tb_p = Tb
        L2_p = L2
        Texc_p = Texc
        Kp_p = Kp
        Tw_p = Tw
        T1_p = T1
        T2_p = T2
        T3_p = T3
        T4_p = T4
        C_p = C
        Vref, [guess=Vref_init, description="Reference voltage"]
    end
    
    vars = @variables begin
        x_oel(t) = L1
        x_avr(t) = 0.0
        x_pss_washout(t) = 0.0
        x_pss_lead1(t) = 0.0
        x_pss_lead2(t) = 0.0
        vf_val(t) = Vref_init
        v_pss(t) = 0.0
        pss_input(t)
        pss_washout(t)
        pss_lead1(t)
        pss_lead2(t)
        ifd_error(t)
        oel_in_sig(t)
        oel_switch(t)
        oel_error_signal(t)
        min_gate_uses_oel(t)
        err_v_sig(t)
        err_i_sig(t)
        err_takeover(t)
        err_selected(t)
        vr_cmd(t)
        vf_error(t)
    end
    
    # OEL timer/integrator input:
    # If Ifd < Ilim: integrator integrates -1.0 (resets towards lower limit L1)
    # If Ifd >= Ilim: integrator integrates f + r * (Ifd - Ilim), triggering overload accumulation
    ifd_err = i_fd.u - ilim_fd_p
    oel_in = ifelse(ifd_err < 0.0,
                    ifelse(ifd_err < -0.1, -1.0, 0.0),
                    f_p + r_p * ifd_err)
    
    omega_dev = w.u - 1.0
    y_washout = Kp_p * (omega_dev - x_pss_washout) / Tw_p
    y_lead1 = x_pss_lead1 + (T1_p / T2_p) * (y_washout - x_pss_lead1)
    y_lead2 = x_pss_lead2 + (T3_p / T4_p) * (y_lead1 - x_pss_lead2)
    pss_limited = ifelse(y_lead2 > C_p, C_p, ifelse(y_lead2 < -C_p, -C_p, y_lead2))

    # OEL is active when integrator value x_oel becomes positive (> 0.0)
    oel_active = x_oel > 0.0
    
    err_v = Vref + v_pss - v_mag.u
    err_i = ilim_fd_p - i_fd.u
    oel_err = ifelse(oel_active, err_i, 1e6)
    takeover_err = ifelse(err_v < oel_err, err_v, oel_err)
    min_gate_oel_selected = oel_err < err_v
    
    # Takeover Min-Gate:
    # The OEL switch feeds a very large value into the minimum gate when inactive.
    # Once active, the current-limit error competes with the voltage error. This
    # makes reset-under-voltage-control visible: the gate can still select err_v.
    err = takeover_err
                 
    # Lead-lag block (transient gain reduction)
    Vr = G_p * (x_avr + (Ta_p / Tb_p) * (err - x_avr))
    
    eqs = [
        # OEL timer/integrator with lower limit L1. The block diagram does not
        # impose a practical upper limit; use a high ceiling only for numerics.
        Differential(t)(x_oel) ~ limited_integrator_derivative(x_oel, oel_in, L1_p, 1e6),
                                        
        # Lead-lag filter state
        Differential(t)(x_avr) ~ (err - x_avr) / Tb_p,

        # PSS washout and two cascaded lead-lag filters, using rotor speed as input.
        Differential(t)(x_pss_washout) ~ (omega_dev - x_pss_washout) / Tw_p,
        Differential(t)(x_pss_lead1) ~ (y_washout - x_pss_lead1) / T2_p,
        Differential(t)(x_pss_lead2) ~ (y_lead1 - x_pss_lead2) / T4_p,
        v_pss ~ pss_limited,
        pss_input ~ omega_dev,
        pss_washout ~ y_washout,
        pss_lead1 ~ y_lead1,
        pss_lead2 ~ y_lead2,

        # Observable OEL/AVR internal signals for step-by-step validation.
        ifd_error ~ ifd_err,
        oel_in_sig ~ oel_in,
        oel_switch ~ ifelse(oel_active, 1.0, 0.0),
        oel_error_signal ~ oel_err,
        min_gate_uses_oel ~ ifelse(min_gate_oel_selected, 1.0, 0.0),
        err_v_sig ~ err_v,
        err_i_sig ~ err_i,
        err_takeover ~ takeover_err,
        err_selected ~ err,
        vr_cmd ~ Vr,
        vf_error ~ Vr - vf_val,
        
        # Exciter state with limits [0.0, L2]
        Differential(t)(vf_val) ~ limited_integrator_derivative(vf_val, Vr - vf_val, 0.0, L2_p) / Texc_p,
                                          
        # Connect output port
        vf.u ~ vf_val
    ]
    
    sys = System(eqs, t; name, systems=[v_mag, i_fd, w, vf])
    set_mtk_defaults!(sys, defaults)
    return sys
end

"""
Build the Nordic network with dynamic step-down LTCs and dynamic generators (GENROU/GENSAL + AVR + OEL).
"""
const EFD0_DICT = Dict{String, Float64}(
    "g1" => 1.5235551646660663,
    "g2" => 1.3425368066985106,
    "g3" => 1.4770594697157722,
    "g4" => 1.403168926920756,
    "g5" => 1.6980688120374814,
    "g6" => 2.7972372920929462,
    "g7" => 2.719982798794151,
    "g8" => 1.8100531585479158,
    "g9" => 1.5415821592115664,
    "g10" => 1.7555236578055544,
    "g11" => 1.6588949516405567,
    "g12" => 1.7842811511940513,
    "g13" => 1.4399580059625108,
    "g14" => 2.925385458981704,
    "g15" => 2.7361669451973083,
    "g16" => 2.677148931665763,
    "g17" => 2.354560543599845,
    "g18" => 2.5939811408176494,
    "g19" => 1.6085059165664057,
)

function build_nordic_network_dynamic(; G_fault=20.0, t_fault=2.0, t_clear=2.1, trip_line=true, T_ltc=30.0)
    buses = Any[]
    
    for label in BUS_LABELS
        if label != "g20" && haskey(GEN_OP_A, label)
            Pmw, _, Vset = GEN_OP_A[label]
            components = Any[]
            
            # Nominal MVA base (Snom) from GSU transformer definitions
            Snom = 100.0
            for (tname, gname, busname, _, _, trans_Snom) in STEP_UP_TRANSFORMERS
                if gname == label
                    Snom = trans_Snom
                    break
                end
            end
            
            # Determine machine parameters based on Table 2.12
            is_round_rotor = label in ["g6", "g7", "g14", "g15", "g16", "g17", "g18"]
            pmech_val = Pmw / Snom
            
            gen_model = if is_round_rotor
                H = 6.0
                Library.PSSE_GENROU(
                    name = :gen,
                    pmech_input = true,
                    pmech_set = pmech_val,
                    M_b = Snom,
                    S_b = 100.0,
                    fn = 50.0,
                    H = H,
                    D = 15.0,
                    Xd = 2.20,
                    Xq = 2.00,
                    Xpd = 0.30,
                    Xpq = 0.40,
                    Xppd = 0.20,
                    Xppq = 0.20,
                    Xl = 0.15,
                    Tpd0 = 7.0,
                    Tpq0 = 1.5,
                    Tppd0 = 0.05,
                    Tppq0 = 0.05,
                    S10 = 0.1,
                    S12 = 0.3,
                    R_a = 0.0
                )
            else
                # Salient pole machines (g13 vs others)
                is_g13 = label == "g13"
                H = is_g13 ? 2.0 : 3.0
                Xd_val = is_g13 ? 1.55 : 1.10
                Xq_val = is_g13 ? 1.00 : 0.70
                Xpd_val = is_g13 ? 0.30 : 0.25
                Tpd0_val = is_g13 ? 7.0 : 5.0
                
                Library.PSSE_GENSAL(
                    name = :gen,
                    pmech_input = true,
                    pmech_set = pmech_val,
                    M_b = Snom,
                    S_b = 100.0,
                    fn = 50.0,
                    H = H,
                    D = 15.0,
                    Xd = Xd_val,
                    Xq = Xq_val,
                    Xpd = Xpd_val,
                    Xppd = 0.20,
                    Xppq = 0.20,
                    Xl = 0.15,
                    Tpd0 = Tpd0_val,
                    Tppd0 = 0.05,
                    Tppq0 = 0.10,
                    S10 = 0.1,
                    S12 = 0.3,
                    R_a = 0.0
                )
            end
            
            # Determine AVR & OEL parameters based on Table 2.13
            is_fixed_time = label in ["g6", "g7", "g11", "g12"]
            ilim_fd_val = is_round_rotor ? 3.0618 : (label == "g13" ? 2.9579 : 1.8991)
            
            f_val = is_fixed_time ? 1.0 : 0.0
            r_val = is_fixed_time ? 0.0 : 1.0
            
            L1_val = if is_fixed_time
                -20.0
            elseif label == "g13"
                -17.0
            elseif is_round_rotor
                -18.0
            else
                -11.0
            end
            
            G_val = is_round_rotor ? 120.0 : (label == "g13" ? 50.0 : 70.0)
            Ta_val = label in ["g6", "g7", "g14", "g15", "g16", "g17", "g18"] ? 5.0 : (label == "g13" ? 4.0 : 10.0)
            Tb_val = label in ["g6", "g7", "g14", "g15", "g16", "g17", "g18"] ? 12.5 : 20.0
            L2_val = is_round_rotor ? 5.0 : 4.0

            # PSS parameters from PES-TR19 Table 2.13.
            has_pss = !(label in ["g13", "g19", "g20"])
            Kp_val = has_pss ? (label in ["g4", "g17", "g18"] ? 150.0 : 75.0) : 0.0
            Tw_val = 15.0
            T1_val = is_round_rotor ? 0.22 : 0.20
            T2_val = is_round_rotor ? 0.012 : 0.010
            
            efd0_val = get(EFD0_DICT, label, 1.0)
            V0_val = Vset + efd0_val / G_val
            avr_model = AVR(
                name = :avr,
                ifdlim = ilim_fd_val,
                Ta = Ta_val,
                Tb = Tb_val,
                G = G_val,
                Kp = Kp_val,
                Tw = Tw_val,
                T1 = T1_val,
                T2 = T2_val,
                PSS_act = has_pss ? 1.0 : 0.0,
                C = 0.1,
                L1 = L1_val,
                L2 = L2_val,
                Vset_pf = Vset,
                V0 = V0_val
            )
            
            gov_model = Gov(
                name = :gov,
                Sigma = 0.04,
                P0 = pmech_val
            )
            
            turb_model = HydroTurbine(
                name = :turb,
                Tw = 1.0,
                z_input = true
            )
            
            # Build CompositeInjector
            eqs = [
                # AVR connections
                connect(avr_model.ve_out, gen_model.EFD_in),
                connect(gen_model.ETERM_out, avr_model.ut),
                connect(gen_model.XADIFD_out, avr_model.ie),
                avr_model.xspeed.u ~ gen_model.w + 1.0,
                
                # Gov connections
                gov_model.xspeed.u ~ gen_model.w + 1.0,
                connect(gen_model.PELEC_out, gov_model.pgt),
                
                # Turbine connections
                connect(gov_model.z_out, turb_model.z),
                connect(turb_model.pt_out, gen_model.PMECH_in)
            ]
            
            comp_gen = CompositeInjector([gen_model, avr_model, gov_model, turb_model], eqs; name=Symbol("comp_gen_", label))
            push!(components, comp_gen)
            
            # Compile bus
            bus = compile_bus(MTKBus(components...); vidx=idx(label), name=Symbol("bus_", label))
            pf_model = pfPV(P=Pmw / SBASE_MVA, V=Vset)
            if haskey(INIT_VOLTAGE, label)
                V, deg = INIT_VOLTAGE[label]
                phasor = V * cis(deg2rad(deg))
                set_voltage!(bus, phasor)
                set_voltage!(pf_model, phasor)
            end
            set_pfmodel!(bus, pf_model)
            push!(buses, bus)
        else
            push!(buses, make_bus(label; G_fault=G_fault, t_fault=t_fault, t_clear=t_clear))
        end
    end
    
    lines = Any[]
    
    # 1. Transmission Lines
    line_groups = Dict{Tuple{String, String, Float64}, Vector{Tuple{String, Float64, Float64, Float64}}}()
    for (name, from, to, Rohm, Xohm, Bhalf_microS) in LINE_DATA
        R, X, Bhalf = line_pu(from, Rohm, Xohm, Bhalf_microS)
        t_open = (trip_line && name == "4032-4044") ? t_clear : Inf
        key = (from, to, t_open)
        push!(get!(line_groups, key, Tuple{String, Float64, Float64, Float64}[]), (name, R, X, Bhalf))
    end

    for ((from, to, t_open), group) in line_groups
        y = sum(1 / (R + im * X) for (_, R, X, _) in group)
        z = 1 / y
        Bhalf = sum(item[4] for item in group)
        name = join(first.(group), "_")
        push!(lines, make_line(name, from, to, real(z), imag(z), Bhalf; t_open))
    end

    # 2. Step-up & Interlevel Transformers (remain static PiLine models)
    transformer_groups = Dict{Tuple{String, String, Float64}, Vector{Tuple{String, Float64}}}()
    for (name, from, to, Xown, n, Snom) in vcat(STEP_UP_TRANSFORMERS, INTERLEVEL_TRANSFORMERS)
        X = transformer_x_pu(Xown, Snom)
        key = (from, to, n)
        push!(get!(transformer_groups, key, Tuple{String, Float64}[]), (name, X))
    end

    for ((from, to, n), group) in transformer_groups
        Xeq = 1 / sum(1 / X for (_, X) in group)
        name = join(first.(group), "_")
        @named xf = Library.PiLine(R=0.0, X=Xeq, B_src=0.0, B_dst=0.0, r_src=1.0, r_dst=1 / n)
        push!(lines, compile_line(MTKLine(xf); src=idx(from), dst=idx(to), name=Symbol("xf_", replace(name, "-" => "_"))))
    end

    # 3. Step-down Transformers (static PiLine models with mutable r_dst parameter)
    for (name, from, to, Xown, n, Snom) in STEP_DOWN_TRANSFORMERS
        Vref = 1.0
        if haskey(LOAD_OP_A, from)
            _, _, Vref = LOAD_OP_A[from]
        end
        
        X = transformer_x_pu(Xown, Snom)
        m0 = 1 / n
        
        @named ltc_xf = Library.PiLine(R=0.0, X=X, B_src=0.0, B_dst=0.0, r_src=1.0, r_dst=m0)
        line = compile_line(MTKLine(ltc_xf); src=idx(from), dst=idx(to), name=Symbol("ltc_", replace(name, "-" => "_")))
        
        @named pf_ltc = Library.PiLine(R=0.0, X=X, B_src=0.0, B_dst=0.0, r_src=1.0, r_dst=m0)
        set_pfmodel!(line, compile_line(MTKLine(pf_ltc); src=idx(from), dst=idx(to), name=Symbol("pf_ltc_", replace(name, "-" => "_"))))
        
        push!(lines, line)
    end

    return Network(buses, lines; warn_order=false)
end

# 4. Custom initialization function
function initialize_nordic_dynamic(nw; verbose=false)
    pfnw = PowerDynamics.powerflow_model(nw)
    pfs0 = NWState(pfnw)
    pfs = PowerDynamics.solve_powerflow(nw; pfnw=pfnw, pfs0=pfs0, verbose=false)
    interf = NetworkDynamics.interface_values(pfs)
    pfconstraints = PowerDynamics.specialize_pfinitconstraints(nw, pfs)
    pfformulas = PowerDynamics.specialize_pfinitformulas(nw, pfs)

    # Construct custom overrides to free vf_val and x_avr from defaults list
    defaults = Dict{Any, Any}()
    guesses = Dict{Any, Any}()

    for (k, v) in interf
        defaults[k] = v
    end

    for label in BUS_LABELS
        if label != "g20" && haskey(GEN_OP_A, label)
            Pmw, _, Vset = GEN_OP_A[label]
            Snom = 100.0
            for (tname, gname, busname, _, _, trans_Snom) in STEP_UP_TRANSFORMERS
                if gname == label
                    Snom = trans_Snom
                    break
                end
            end
            pmech_val = Pmw / Snom
            
            vidx_val = idx(label)
            # Remove defaults for internal states
            defaults[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊x3"))] = nothing
            defaults[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊x4"))] = nothing
            defaults[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊x5"))] = nothing
            defaults[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊gov₊x"))] = nothing
            defaults[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊gov₊x1"))] = nothing
            defaults[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊turb₊x"))] = nothing
            defaults[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊int2₊internal"))] = nothing
            defaults[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊ll₊internal"))] = nothing
            defaults[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊int1₊internal"))] = nothing
            defaults[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊gov₊aint₊internal"))] = nothing
            
            has_pss = !(label in ["g13", "g19", "g20"])
            Kp_val = has_pss ? (label in ["g4", "g17", "g18"] ? 150.0 : 75.0) : 0.0
            guesses[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊x3"))] = Kp_val
            guesses[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊x4"))] = 0.0
            guesses[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊x5"))] = 0.0
            guesses[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊gov₊x"))] = pmech_val
            guesses[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊gov₊x1"))] = pmech_val
            guesses[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊turb₊x"))] = pmech_val
            is_round_rotor = label in ["g6", "g7", "g14", "g15", "g16", "g17", "g18"]
            is_fixed_time = label in ["g6", "g7", "g11", "g12"]
            efd0_val = get(EFD0_DICT, label, 1.0)
            G_val = is_round_rotor ? 120.0 : (label == "g13" ? 50.0 : 70.0)
            
            guesses[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊int2₊internal"))] = efd0_val
            guesses[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊ll₊internal"))] = efd0_val / G_val
            is_fixed_time = label in ["g6", "g7", "g11", "g12"]
            L1_val = if is_fixed_time
                -20.0
            elseif label == "g13"
                -17.0
            elseif is_round_rotor
                -18.0
            else
                -11.0
            end

            guesses[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊avr₊int1₊internal"))] = L1_val
            guesses[NetworkDynamics.VIndex(vidx_val, Symbol("comp_gen_", label, "₊gov₊aint₊internal"))] = pmech_val
        end
    end

    s0 = NetworkDynamics.initialize_componentwise(
        nw;
        default_overrides=defaults,
        guess_overrides=guesses,
        additional_initconstraint=pfconstraints,
        additional_initformula=pfformulas,
        verbose,
        subverbose=false,
        tol=1e-3,
        nwtol=1e-3,
        t=0.0,
    )
    return s0, pfs
end
