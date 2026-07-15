# -*- coding: utf-8 -*-
"""
Python script to execute Nordic dynamic simulation and replicate PESTR19 Figures 3.1 - 3.6 using juliacall.
"""

import os
import shutil
import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# Ensure standard output is unbuffered
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(line_buffering=True)

# Define path configurations
ROOT = Path(__file__).resolve().parent
JULIA_ENV_FILE = ROOT / "models" / "continuous_ltc" / "nordic_dynamic_simulation_remake_OEL.jl"
JULIA_PROJECT = ROOT / "models"

def initialize_julia():
    preload = os.environ.get("NORDIC_PRELOAD_LIBS")
    if preload:
        import ctypes
        for library in preload.split(os.pathsep):
            ctypes.CDLL(library, mode=ctypes.RTLD_GLOBAL)

    print("Initializing Julia environment via juliacall...")
    julia_exe = os.environ.get("NORDIC_JULIA_EXE") or shutil.which("julia")
    if julia_exe:
        os.environ.setdefault("PYTHON_JULIACALL_EXE", julia_exe)
    os.environ.setdefault("PYTHON_JULIACALL_PROJECT", str(JULIA_PROJECT))
    if depot := os.environ.get("NORDIC_JULIA_DEPOT_PATH"):
        os.environ.setdefault("JULIA_DEPOT_PATH", depot)
    
    from juliacall import Main as jl
    jl.seval("using PowerDynamics")
    jl.seval("using OrdinaryDiffEq")
    jl.seval("using NetworkDynamics")
    
    print(f"Loading Julia model from: {JULIA_ENV_FILE}")
    jl.include(str(JULIA_ENV_FILE))
    return jl

def main():
    import argparse
    parser = argparse.ArgumentParser(description="Nordic test system with continuous LTC")
    parser.add_argument("--end-time", type=float, default=200.0)
    parser.add_argument("--save-at", type=float, default=0.2)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "output" / "continuous_ltc")
    args = parser.parse_args()

    jl = initialize_julia()
    
    print("Building Nordic network (Scenario 1 with continuous LTC)...")
    # Fault at t=2.0s, cleared at t= clearing time (2.1s), continuous LTC time constant T_ltc = 30.0s
    nw = jl.build_nordic_network_dynamic(G_fault=20.0, t_fault=2.0, t_clear=2.1, T_ltc=30.0)
    
    print("Solving initial power flow and state initialization...")
    s0, pfs = jl.initialize_nordic_dynamic(nw, verbose=True)
    
    print(f"Preparing ODE Problem (0.0 to {args.end_time:.1f}s)...")
    prob = jl.ODEProblem(nw, s0, (0.0, args.end_time))
    
    print("Solving DAE system via Rodas5P solver...")
    # Matches solver settings in run_nordic_dynamic_scenario1.jl
    sol = jl.solve(
        prob, jl.Rodas5P(), reltol=1e-5, abstol=1e-5,
        saveat=args.save_at,
        tstops=[t for t in (2.0, 2.1) if t <= args.end_time],
    )
    
    print(f"Simulation ended. Status: {sol.retcode} | Final time: {sol.t[-1]:.2f}s")
    
    # Extract timeseries data
    times = np.array(sol.t)
    
    # Helper to resolve bus index
    def get_bus_idx(label):
        return jl.idx(label)
        
    # Helper to resolve transformer edge index
    dist_buses = list(jl.DISTRIBUTION_BUSES)
    transformers = list(jl.STEP_DOWN_TRANSFORMERS)
    
    def get_transformer_edge_idx(name):
        # find the corresponding distribution bus
        from_bus = None
        for trans in transformers:
            if trans[0] == name:
                from_bus = trans[1]
                break
        if from_bus is not None and from_bus in dist_buses:
            return dist_buses.index(from_bus) + 1 # 1-indexed for Julia
        return None

    print("Extracting physical variables for plotting...")
    
    # 1. Transmission Voltages (Figure 3.1)
    v_1041 = []
    v_1042 = []
    v_4012 = []
    v_4062 = []
    
    idx_1041 = get_bus_idx("1041")
    idx_1042 = get_bus_idx("1042")
    idx_4012 = get_bus_idx("4012")
    idx_4062 = get_bus_idx("4062")
    
    # 2. Field Currents (Figure 3.2 & 3.3)
    # Limited generators
    ifd_g12 = []
    ifd_g14 = []
    ifd_g7 = []
    ifd_g11 = []
    ifd_g6 = []
    ifd_g15 = []
    ifd_g16 = []
    # Non-limited generators
    ifd_g8 = []
    ifd_g18 = []
    ifd_g9 = []
    
    # 3. Terminal Voltages (Figure 3.4)
    vt_g6 = []
    vt_g7 = []
    
    # 4. Transformer Ratios (Figure 3.5 & 3.6)
    ratio_41_4041 = []
    ratio_42_4042 = []
    ratio_43_4043 = []
    ratio_1_1041 = []
    ratio_2_1042 = []
    ratio_3_1043 = []
    
    # 5. Load Bus 1 Voltage (Figure 3.6)
    v_load1 = []
    idx_load1 = get_bus_idx("1")
    
    # Define sym constants
    sym_u_mag = jl.Symbol("busbar₊u_mag")
    sym_ltc_m = jl.Symbol("ltc_xf₊m")
    
    for t_val in times:
        # Transmission Voltages
        v_1041.append(sol(t_val, idxs=jl.VIndex(idx_1041, sym_u_mag)))
        v_1042.append(sol(t_val, idxs=jl.VIndex(idx_1042, sym_u_mag)))
        v_4012.append(sol(t_val, idxs=jl.VIndex(idx_4012, sym_u_mag)))
        v_4062.append(sol(t_val, idxs=jl.VIndex(idx_4062, sym_u_mag)))
        
        # Load Bus 1 Voltage
        v_load1.append(sol(t_val, idxs=jl.VIndex(idx_load1, sym_u_mag)))
        
        # Limited generator field currents
        ifd_g12.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g12"), jl.Symbol("comp_gen_g12₊avr₊i_fd₊u"))))
        ifd_g14.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g14"), jl.Symbol("comp_gen_g14₊avr₊i_fd₊u"))))
        ifd_g7.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g7"), jl.Symbol("comp_gen_g7₊avr₊i_fd₊u"))))
        ifd_g11.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g11"), jl.Symbol("comp_gen_g11₊avr₊i_fd₊u"))))
        ifd_g6.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g6"), jl.Symbol("comp_gen_g6₊avr₊i_fd₊u"))))
        ifd_g15.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g15"), jl.Symbol("comp_gen_g15₊avr₊i_fd₊u"))))
        ifd_g16.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g16"), jl.Symbol("comp_gen_g16₊avr₊i_fd₊u"))))
        
        # Non-limited generator field currents
        ifd_g8.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g8"), jl.Symbol("comp_gen_g8₊avr₊i_fd₊u"))))
        ifd_g18.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g18"), jl.Symbol("comp_gen_g18₊avr₊i_fd₊u"))))
        ifd_g9.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g9"), jl.Symbol("comp_gen_g9₊avr₊i_fd₊u"))))
        
        # Terminal Voltages
        vt_g6.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g6"), jl.Symbol("comp_gen_g6₊gen₊ETERM_out₊u"))))
        vt_g7.append(sol(t_val, idxs=jl.VIndex(get_bus_idx("g7"), jl.Symbol("comp_gen_g7₊gen₊ETERM_out₊u"))))
        
        # Transformer ratios
        ratio_41_4041.append(sol(t_val, idxs=jl.EIndex(get_transformer_edge_idx("41-4041"), sym_ltc_m)))
        ratio_42_4042.append(sol(t_val, idxs=jl.EIndex(get_transformer_edge_idx("42-4042"), sym_ltc_m)))
        ratio_43_4043.append(sol(t_val, idxs=jl.EIndex(get_transformer_edge_idx("43-4043"), sym_ltc_m)))
        ratio_1_1041.append(sol(t_val, idxs=jl.EIndex(get_transformer_edge_idx("1-1041"), sym_ltc_m)))
        ratio_2_1042.append(sol(t_val, idxs=jl.EIndex(get_transformer_edge_idx("2-1042"), sym_ltc_m)))
        ratio_3_1043.append(sol(t_val, idxs=jl.EIndex(get_transformer_edge_idx("3-1043"), sym_ltc_m)))
        
    print("Generating Matplotlib plots matching target figures...")
    graph_dir = args.output_dir.resolve()
    os.makedirs(graph_dir, exist_ok=True)
    
    # ----------------------------------------------------
    # Figure 3.1: Transmission Voltages
    # ----------------------------------------------------
    plt.figure(figsize=(10, 6.2))
    plt.plot(times, v_1041, label="Bus 1041", color="red", linewidth=2.0)
    plt.plot(times, v_1042, label="Bus 1042", color="blue", linewidth=2.0)
    plt.plot(times, v_4012, label="Bus 4012", color="green", linewidth=2.0)
    plt.plot(times, v_4062, label="Bus 4062", color="orange", linewidth=2.0)
    plt.xlabel("Time [s]")
    plt.ylabel("Voltage Magnitude [p.u.]")
    plt.title("Figure 3.1: Transmission Voltages")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.xlim(0, 200)
    plt.ylim(0.5, 1.1)
    plt.legend(title="Transmission Buses", loc="lower left")
    plt.savefig(graph_dir / "nordic_fig3_1.png", dpi=300)
    plt.close()
    
    # ----------------------------------------------------
    # Figure 3.2: Field Currents (Limited Generators)
    # ----------------------------------------------------
    plt.figure(figsize=(10, 6.2))
    plt.plot(times, ifd_g12, label="Generator g12", color="red", linewidth=2.0)
    plt.plot(times, ifd_g14, label="Generator g14", color="blue", linewidth=2.0)
    plt.plot(times, ifd_g7, label="Generator g7", color="green", linewidth=2.0)
    plt.plot(times, ifd_g11, label="Generator g11", color="orange", linewidth=2.0)
    plt.plot(times, ifd_g6, label="Generator g6", color="purple", linewidth=2.0)
    plt.plot(times, ifd_g15, label="Generator g15", color="brown", linewidth=2.0)
    plt.plot(times, ifd_g16, label="Generator g16", color="magenta", linewidth=2.0)
    plt.xlabel("Time [s]")
    plt.ylabel("Field Current i_fd [p.u.]")
    plt.title("Figure 3.2: Field Currents (Limited Generators)")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.xlim(0, 200)
    plt.ylim(1.0, 3.5)
    plt.legend(loc="upper left")
    plt.savefig(graph_dir / "nordic_fig3_2.png", dpi=300)
    plt.close()
    
    # ----------------------------------------------------
    # Figure 3.3: Field Currents (Non-Limited Generators)
    # ----------------------------------------------------
    plt.figure(figsize=(10, 6.2))
    plt.plot(times, ifd_g8, label="Generator g8", color="blue", linewidth=2.0)
    plt.plot(times, ifd_g18, label="Generator g18", color="red", linewidth=2.0)
    plt.plot(times, ifd_g9, label="Generator g9", color="green", linewidth=2.0)
    plt.xlabel("Time [s]")
    plt.ylabel("Field Current i_fd [p.u.]")
    plt.title("Figure 3.3: Field Currents (Non-Limited Generators)")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.xlim(0, 200)
    plt.ylim(1.4, 3.0)
    plt.legend(loc="upper left")
    plt.savefig(graph_dir / "nordic_fig3_3.png", dpi=300)
    plt.close()
    
    # ----------------------------------------------------
    # Figure 3.4: Terminal Voltages
    # ----------------------------------------------------
    plt.figure(figsize=(10, 6.2))
    plt.plot(times, vt_g6, label="Generator g6", color="blue", linewidth=2.0)
    plt.plot(times, vt_g7, label="Generator g7", color="red", linewidth=2.0)
    plt.xlabel("Time [s]")
    plt.ylabel("Terminal Voltage [p.u.]")
    plt.title("Figure 3.4: Terminal Voltages")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.xlim(0, 200)
    plt.ylim(0.6, 1.1)
    plt.legend(loc="lower left")
    plt.savefig(graph_dir / "nordic_fig3_4.png", dpi=300)
    plt.close()
    
    # ----------------------------------------------------
    # Figure 3.5: Distribution Transformer Ratios
    # ----------------------------------------------------
    plt.figure(figsize=(10, 6.2))
    plt.plot(times, ratio_41_4041, label="Transformer 41-4041", color="red", linewidth=2.0)
    plt.plot(times, ratio_42_4042, label="Transformer 42-4042", color="blue", linewidth=2.0)
    plt.plot(times, ratio_43_4043, label="Transformer 43-4043", color="green", linewidth=2.0)
    plt.plot(times, ratio_1_1041, label="Transformer 1-1041", color="orange", linewidth=2.0)
    plt.plot(times, ratio_2_1042, label="Transformer 2-1042", color="purple", linewidth=2.0)
    plt.plot(times, ratio_3_1043, label="Transformer 3-1043", color="brown", linewidth=2.0)
    plt.xlabel("Time [s]")
    plt.ylabel("Transformer Ratio m [p.u.]")
    plt.title("Figure 3.5: Distribution Transformer Ratios")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.xlim(0, 200)
    plt.ylim(0.88, 1.05)
    plt.legend(loc="lower left")
    plt.savefig(graph_dir / "nordic_fig3_5.png", dpi=300)
    plt.close()
    
    # ----------------------------------------------------
    # Figure 3.6: Unsuccessful Voltage Restoration at Bus 1
    # ----------------------------------------------------
    plt.figure(figsize=(10, 6.2))
    plt.plot(times, v_load1, label="Voltage magnitude at Bus 1", color="blue", linewidth=2.0)
    plt.plot(times, ratio_1_1041, label="Ratio of transformer 1-1041", color="red", linewidth=2.0)
    plt.xlabel("Time [s]")
    plt.ylabel("Magnitude [p.u.]")
    plt.title("Figure 3.6: Unsuccessful Voltage Restoration at Bus 1")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.xlim(0, 200)
    plt.ylim(0.88, 1.03)
    plt.legend(loc="lower left")
    plt.savefig(graph_dir / "nordic_fig3_6.png", dpi=300)
    plt.close()
    
    print("Exporting g14 limited-OEL internal signals for comparison...")
    g14_idx = get_bus_idx("g14")
    debug_cols = [
        "ifd_error",
        "oel_in_sig",
        "oel_timer_input",
        "oel_switch",
        "oel_error_signal",
        "min_gate_uses_oel",
        "oel_reset_request",
        "x_oel",
        "err_v_sig",
        "err_i_sig",
        "err_takeover",
        "err_selected",
        "vr_cmd",
        "vf_error",
        "vf_val",
        "pss_input",
        "pss_washout",
        "pss_lead1",
        "pss_lead2",
        "v_pss",
    ]
    debug_data = {"Time in s": times}
    for col in debug_cols:
        sym = jl.Symbol(f"comp_gen_g14₊avr₊{col}")
        debug_data[col] = np.array([sol(t_val, idxs=jl.VIndex(g14_idx, sym)) for t_val in times], dtype=float)
    debug_csv = graph_dir / "g14_limited_oel_internal.csv"
    with debug_csv.open("w", encoding="utf-8") as f:
        f.write(",".join(debug_data.keys()) + "\n")
        for row in zip(*debug_data.values()):
            f.write(",".join(f"{float(value):.9g}" for value in row) + "\n")

    print(f"All Figures 3.1 - 3.6 successfully generated and saved to '{graph_dir}/nordic_fig3_*.png'")
    print(f"g14 limited-OEL internal signals saved to '{debug_csv}'")

if __name__ == "__main__":
    main()
