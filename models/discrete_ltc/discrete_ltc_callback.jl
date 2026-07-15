"""
LTC discrete tap callback helper — included by Python run script.

Defines `setup_discrete_ltc_callback(nw)` which returns a DiscreteCallback
implementing step-wise LTC control via PiLine parameter updates with
strict PESTR19 delays (tau1/tau2).
"""

const LTC_DELAYS = Dict{String, Tuple{Float64, Float64}}(
    "11-1011" => (30.0, 8.0),
    "12-1012" => (30.0, 9.0),
    "13-1013" => (30.0, 10.0),
    "22-1022" => (30.0, 11.0),
    "1-1041"  => (29.0, 12.0),
    "2-1042"  => (29.0, 8.0),
    "3-1043"  => (29.0, 9.0),
    "4-1044"  => (29.0, 10.0),
    "5-1045"  => (29.0, 11.0),
    "31-2031" => (29.0, 12.0),
    "32-2032" => (31.0, 8.0),
    "41-4041" => (31.0, 9.0),
    "42-4042" => (31.0, 10.0),
    "43-4043" => (31.0, 11.0),
    "46-4046" => (31.0, 12.0),
    "47-4047" => (30.0, 8.0),
    "51-4051" => (30.0, 9.0),
    "61-4061" => (30.0, 10.0),
    "62-4062" => (30.0, 11.0),
    "63-4063" => (30.0, 12.0),
    "71-4071" => (31.0, 9.0),
    "72-4072" => (31.0, 11.0)
)

"""
    setup_discrete_ltc_callback(nw; tap_step, db, delay, tap_history)

Build a `DiscreteCallback` for discrete LTC tap control updating the r_dst parameter of PiLines.
"""
function setup_discrete_ltc_callback(nw;
                                     tap_step     = 0.01,
                                     db           = 0.015,
                                     m_min        = 1/1.20,
                                     m_max        = 1/0.88,
                                     tap_history  = nothing)

    # Build LTC info list from the known STEP_DOWN_TRANSFORMERS
    struct_list = []
    for (name, from_bus, to_bus, Xown, n, Snom) in STEP_DOWN_TRANSFORMERS
        ltc_sym_str = "ltc_" * replace(name, "-" => "_")
        src_vidx    = idx(from_bus)
        Vref        = haskey(LOAD_OP_A, from_bus) ? LOAD_OP_A[from_bus][3] : 1.0

        # Scan edges to find matching EIndex using unique_enames Dict
        eidx_found = 0
        for (k, v) in nw.im.unique_enames
            if string(k) == ltc_sym_str
                eidx_found = v
                break
            end
        end
        if eidx_found == 0
            @warn "LTC edge not found for: $ltc_sym_str"
            continue
        end
        push!(struct_list, (eidx=eidx_found, src_vidx=src_vidx, Vref=Vref, name=name))
    end

    println("Discrete LTC: found $(length(struct_list)) transformers")

    # Resolve parameter symbols (r_dst) for each LTC edge
    r_dst_syms = Vector{Union{Symbol,Nothing}}(undef, length(struct_list))
    for (i, info) in enumerate(struct_list)
        eidx = info.eidx
        p_syms = NetworkDynamics.psym(nw[EIndex(eidx)])
        idx_sym = findfirst(s -> string(s) == "ltc_xf₊r_dst" || endswith(string(s), "r_dst") || string(s) == "r_dst", p_syms)
        r_dst_syms[i] = isnothing(idx_sym) ? nothing : p_syms[idx_sym]
    end

    # State tracking:
    t_out_of_band = fill(NaN, length(struct_list))
    tap_count     = zeros(Int, length(struct_list))
    t_last_change = fill(-Inf, length(struct_list))

    # Effect: check each transformer and step tap parameter if needed
    function ltc_affect!(integrator)
        tt = integrator.t
        nwp = NWParameter(integrator)
        any_modified = false

        for (k, info) in enumerate(struct_list)
            r_dst_sym = r_dst_syms[k]
            isnothing(r_dst_sym) && continue

            try
                # Read current tap ratio m (which is r_dst) from parameters
                m_cur = nwp[EIndex(info.eidx, r_dst_sym)]

                # Voltage at src bus
                ur_sym = VIndex(info.src_vidx, Symbol("busbar₊u_r"))
                ui_sym = VIndex(info.src_vidx, Symbol("busbar₊u_i"))
                ur = integrator[ur_sym]
                ui = integrator[ui_sym]
                V  = sqrt(ur^2 + ui^2)

                # Check deadband: [Vref - db, Vref + db]
                out_of_band = (V < info.Vref - db) || (V > info.Vref + db)

                if out_of_band
                    if isnan(t_out_of_band[k])
                        t_out_of_band[k] = tt
                        tap_count[k] = 0
                    end

                    elapsed = tt - t_out_of_band[k]
                    tau1, tau2 = get(LTC_DELAYS, info.name, (30.0, 10.0))
                    required_delay = (tap_count[k] == 0) ? tau1 : tau2

                    if elapsed >= required_delay && (tt - t_last_change[k] > 0.1)
                        # Determine direction:
                        # V < Vref - db => need higher V_LV => need smaller n => dn = -0.01
                        # V > Vref + db => need lower V_LV => need larger n => dn = +0.01
                        dn = (V < info.Vref - db) ? -tap_step : tap_step
                        n_cur = 1.0 / m_cur
                        n_new = clamp(n_cur + dn, 0.88, 1.20)

                        if !(n_new ≈ n_cur)
                            m_new = 1.0 / n_new
                            nwp[EIndex(info.eidx, r_dst_sym)] = m_new
                            t_out_of_band[k] = tt
                            t_last_change[k] = tt
                            tap_count[k] += 1
                            any_modified = true
                            if !isnothing(tap_history)
                                push!(tap_history, (tt, info.name, n_new))
                            end
                            println("[t=$(round(tt, digits=2)) s] LTC $(info.name) (edge $(info.eidx)): n $(round(n_cur, digits=3)) -> $(round(n_new, digits=3)) (m=$(round(m_cur, digits=4)) -> $(round(m_new, digits=4))), V = $(round(V, digits=4)) (taps=$(tap_count[k]), delay=$(required_delay)s)")
                        end
                    end
                else
                    t_out_of_band[k] = NaN
                    tap_count[k] = 0
                end
            catch e
                @warn "Strict LTC callback error for $(info.name) at t=$tt: $e"
            end
        end

        if any_modified
            u_modified!(integrator, true)
        end
    end

    # Use DiscreteCallback evaluated periodically every 0.5s starting from t = 2.0s
    dt_check = 0.5
    next_check_time = Ref(2.0)
    condition = (u, t, integrator) -> t >= next_check_time[]
    affect_with_schedule! = function(integrator)
        ltc_affect!(integrator)
        next_check_time[] += dt_check
    end

    cb = DiscreteCallback(condition, affect_with_schedule!; save_positions=(true, true))
    return cb, struct_list
end
