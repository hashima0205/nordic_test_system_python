# Nordic Test System: Continuous and Discrete LTC Models

This repository provides two Python-driven dynamic simulations of the IEEE
PES-TR19 Nordic test system. Both cases use `juliacall` to run Julia models
from Python and reproduce the three-phase fault scenario at bus 4032: the
fault is applied at 2.0 s and cleared at 2.1 s by tripping line 4032--4044.

## Included cases

| Case | LTC representation | Dynamic model | Python entry point |
| --- | --- | --- | --- |
| Continuous LTC | Tap ratio is a continuous dynamic state with a 30 s time constant | Limited-OEL model with AVR, OEL, and PSS | `run_continuous_ltc.py` |
| Discrete LTC | Tap positions change in discrete steps using a callback, deadband, and delay | Luis custom AVR, governor, and hydro-turbine blocks | `run_discrete_ltc.py` |

The continuous model produces six PES-TR19-style figures and a CSV file with
the internal AVR/OEL/PSS signals of generator g14. The discrete model produces
a two-panel plot showing transmission-bus voltages and stepwise LTC tap changes.

## Results

### Continuous LTC: transmission-bus voltages

The curves show the voltage response at buses 1041, 1042, 4012, and 4062.

![Continuous LTC transmission voltages](results/continuous_ltc_transmission_voltages.png)

### Continuous LTC: transformer ratios

The smooth trajectories are a consequence of treating the LTC ratio as a
continuous state rather than a physical sequence of tap positions.

![Continuous LTC tap ratios](results/continuous_ltc_tap_ratios.png)

### Discrete LTC with Luis models

The upper panel shows transmission-bus voltages. The lower panel uses step
plots for the transformer tap positions, making each discrete LTC action visible.

![Discrete LTC voltage and tap response](results/discrete_ltc_voltage_and_taps.png)

## Requirements

- Python 3.10 or later
- Julia 1.11 or later available as `julia` on `PATH`
- Internet access during the first installation of Python and Julia packages

## Installation

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
julia --project=models -e 'using Pkg; Pkg.instantiate()'
```

## Running the simulations

Run the 200 s continuous-LTC case:

```bash
MPLBACKEND=Agg python run_continuous_ltc.py
```

Run the 300 s discrete-LTC case:

```bash
MPLBACKEND=Agg python run_discrete_ltc.py
```

Results are written below `output/`, which is ignored by Git. Both scripts
also accept `--end-time`, `--save-at`, and `--output-dir` options. For example:

```bash
MPLBACKEND=Agg python run_continuous_ltc.py --end-time 3 --output-dir /tmp/continuous-smoke
MPLBACKEND=Agg python run_discrete_ltc.py --end-time 3 --output-dir /tmp/discrete-smoke
```

If Julia is not on `PATH`, set `NORDIC_JULIA_EXE=/path/to/julia`. A custom
Julia depot can be selected with `NORDIC_JULIA_DEPOT_PATH`. On systems with a
Python/Julia OpenSSL conflict, shared libraries can be preloaded using the
colon-separated `NORDIC_PRELOAD_LIBS` variable.

## Repository layout

```text
.
├── run_continuous_ltc.py
├── run_discrete_ltc.py
├── models/
│   ├── Project.toml
│   ├── continuous_ltc/
│   └── discrete_ltc/
└── results/
```

## Reference

IEEE Power & Energy Society, *Test Systems for Voltage Stability Analysis and
Security Assessment*, IEEE PES Technical Report PES-TR19, 2015.

Before using the results in a publication, validate the numerical trajectories
in the target environment and cite the original IEEE PES-TR19 report.
