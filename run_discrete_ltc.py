"""
Nordic Test System Dynamic Simulation — Python wrapper (juliacall)
with **discrete LTC tap control** (DiscreteCallback) using Luis's custom dynamic models.

Usage:
    python run_discrete_ltc.py
"""

import argparse
import os
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SIM_DIR = ROOT / "models" / "discrete_ltc"
JULIA_PROJECT = ROOT / "models"

preload = os.environ.get("NORDIC_PRELOAD_LIBS")
if preload:
    import ctypes
    for library in preload.split(os.pathsep):
        ctypes.CDLL(library, mode=ctypes.RTLD_GLOBAL)

julia_exe = os.environ.get("NORDIC_JULIA_EXE") or shutil.which("julia")
if julia_exe:
    os.environ.setdefault("PYTHON_JULIACALL_EXE", julia_exe)
os.environ.setdefault("PYTHON_JULIACALL_PROJECT", str(JULIA_PROJECT))
if depot := os.environ.get("NORDIC_JULIA_DEPOT_PATH"):
    os.environ.setdefault("JULIA_DEPOT_PATH", depot)

parser = argparse.ArgumentParser(description="Nordic test system with discrete LTC and Luis models")
parser.add_argument("--end-time", type=float, default=300.0)
parser.add_argument("--save-at", type=float, default=0.2)
parser.add_argument("--output-dir", type=Path, default=ROOT / "output" / "discrete_ltc")
args = parser.parse_args()

from juliacall import Main as jl
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

# ---------------------------------------------------------------------------
# 1. Load Julia packages and simulation source
# ---------------------------------------------------------------------------
print("Loading Julia packages...")
jl.seval("using ModelingToolkit")
jl.seval("using ModelingToolkit: @component, t_nounits as t, D_nounits as Dt")
jl.seval("using ModelingToolkitStandardLibrary.Blocks")
jl.seval("using IfElse")
jl.seval("using PowerDynamics")
jl.seval("using NetworkDynamics")
jl.seval("using OrdinaryDiffEq")
jl.seval("Base.size(::NetworkDynamics.VIndex) = ()")
jl.seval("Base.axes(::NetworkDynamics.VIndex) = ()")

def jl_include(f):
    path = str(SIM_DIR / f).replace("\\", "/")
    jl.seval(f'include("{path}")')

print("Loading simulation code...")
jl_include("building_blocks.jl")
jl_include("PowDyn_AVR.jl")
jl_include("PowDyn_Gov.jl")
jl_include("PowDyn_HydroTurbine.jl")
jl_include("nordic_test_system.jl")
jl_include("nordic_discrete_ltc_simulation_luis.jl")  # static PiLine models for LTC
jl_include("discrete_ltc_callback.jl")

# ---------------------------------------------------------------------------
# 2. Build network and initialize
# ---------------------------------------------------------------------------
print("Building Nordic network (Luis models)...")
jl.seval("nw = build_nordic_network_dynamic(G_fault=20.0, t_fault=2.0, t_clear=2.1, T_ltc=30.0)")

print("Initializing network state...")
jl.seval("_s0, _pfs = initialize_nordic_dynamic(nw; verbose=true)")
jl.seval("s0 = _s0")

# ---------------------------------------------------------------------------
# 3. Build discrete LTC callback
# ---------------------------------------------------------------------------
print("Setting up discrete LTC callback...")
jl.seval("tap_history = Tuple{Float64, String, Float64}[]")
jl.seval("ltc_cb, ltc_struct_list = setup_discrete_ltc_callback(nw; tap_step=0.01, db=0.015, tap_history=tap_history)")

# Initialize tap history with pre-fault taps
jl.seval("""
for info in ltc_struct_list
    n0 = 1.0
    for (tname, _, _, _, n, _) in STEP_DOWN_TRANSFORMERS
        if tname == info.name
            n0 = n
            break
        end
    end
    push!(tap_history, (0.0, info.name, n0))
end
""")

# ---------------------------------------------------------------------------
# 4. Solve ODE with discrete LTC callback
# ---------------------------------------------------------------------------
print(f"Solving ODE (0-{args.end_time:g}s, discrete LTC)...")
jl.seval(f"""
prob = ODEProblem(nw, s0, (0.0, {args.end_time}))
# Solve using FBDF solver which is extremely fast and stable for this DAE system
sol  = solve(prob, FBDF();
             reltol=1e-5, abstol=1e-5,
             saveat={args.save_at}, dtmax=1.0,
             tstops=[t for t in (2.0, 2.1) if t <= {args.end_time}],
             callback=ltc_cb)
""")

retcode = str(jl.seval("string(sol.retcode)"))
end_t   = float(jl.seval("sol.t[end]"))
print(f"Simulation finished. retcode={retcode}, end_t={end_t:.1f}s")

# ---------------------------------------------------------------------------
# 5. Extract time-series
# ---------------------------------------------------------------------------
times = np.array(jl.seval("collect(sol.t)"))

# Voltages
voltage_buses  = ["1041", "1042", "4012", "4062"]
voltage_labels = ["Bus 1041", "Bus 1042", "Bus 4012", "Bus 4062"]
voltages = {}
print("Extracting voltage data...")
for bus in voltage_buses:
    jl.seval(f'_bidx = idx("{bus}")')
    arr = np.array(jl.seval(
        "[sol(tt, idxs=VIndex(_bidx, :busbar₊u_mag)) for tt in sol.t]"
    ))
    voltages[bus] = arr

# LTC tap ratios — using tap_history from Julia side
print("Extracting LTC tap data from history...")
history_list = jl.seval("tap_history")
taps_by_name = {}
for entry in history_list:
    t_val = float(entry[0])
    name_val = str(entry[1])
    n_val = float(entry[2])
    m_val = 1.0 / n_val
    taps_by_name.setdefault(name_val, []).append((t_val, m_val))

print(f"Extracted {len(taps_by_name)} LTC tap traces")

# ---------------------------------------------------------------------------
# 6. Plot voltage + LTC taps (2 panels)
# ---------------------------------------------------------------------------
print("Plotting...")
fig = plt.figure(figsize=(13, 9))
gs  = gridspec.GridSpec(2, 1, hspace=0.42)
ax_v = fig.add_subplot(gs[0])
ax_t = fig.add_subplot(gs[1])

# Voltage panel
colors_v = ["#e74c3c", "#3498db", "#2ecc71", "#f39c12"]
for bus, label, col in zip(voltage_buses, voltage_labels, colors_v):
    ax_v.plot(times, voltages[bus], label=label, color=col, linewidth=1.8)

for xv, lbl, col in [(2.0, "Fault (2.0s)", "grey"),
                      (2.1, "Line trip (2.1s)", "black"),
                      (32.0, "LTC start (32s)", "#2980b9")]:
    ax_v.axvline(x=xv, color=col, linestyle="--", linewidth=1.1, label=lbl)

ax_v.set_ylabel("Voltage [p.u.]", fontsize=11)
ax_v.set_title(f"Nordic System (Luis Models) — Discrete LTC — retcode: {retcode}", fontsize=12)
ax_v.legend(loc="lower left", fontsize=8, ncol=2)
ax_v.set_ylim(0.5, 1.12)
ax_v.grid(True, alpha=0.3)

# LTC tap panel (step plot for discrete changes)
if taps_by_name:
    cmap = plt.cm.tab10(np.linspace(0, 1, len(taps_by_name)))
    for (name, pts), col in zip(taps_by_name.items(), cmap):
        pts = sorted(pts, key=lambda x: x[0])
        pts_t = [p[0] for p in pts]
        pts_m = [p[1] for p in pts]
        if end_t > pts_t[-1]:
            pts_t.append(end_t)
            pts_m.append(pts_m[-1])
        ax_t.step(pts_t, pts_m, where="post", label=name, color=col, linewidth=1.4)
    for xv, col in [(2.0, "grey"), (2.1, "black"), (32.0, "#2980b9")]:
        ax_t.axvline(x=xv, color=col, linestyle="--", linewidth=1.1)
    ax_t.set_ylabel("LTC tap ratio m [p.u.]", fontsize=11)
    ax_t.legend(loc="upper left", fontsize=7, ncol=3)
    ax_t.grid(True, alpha=0.3)
else:
    ax_t.text(0.5, 0.5, "No LTC tap data found", ha="center", va="center",
              transform=ax_t.transAxes, fontsize=11)

ax_t.set_xlabel("Time [s]", fontsize=11)
ax_v.set_xlim(0, max(times))
ax_t.set_xlim(0, max(times))

outdir = args.output_dir.resolve()
outdir.mkdir(parents=True, exist_ok=True)
outpath = outdir / "discrete_ltc_voltage_and_taps.png"
plt.savefig(outpath, dpi=150, bbox_inches="tight")
print(f"Plot saved to: {outpath}")
