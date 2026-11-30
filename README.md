# Fitting a compact memristor model to measurement data

Semester project 2 for the module *Neural Networks and Memristive Hardware
Accelerators* (NNMHA), TU Dresden, Chair of Fundamentals of Electrical
Engineering. Supervisor: Dr. Richard Schroedter. Group P.

## Status

| Task | Content | State |
|---|---|---|
| 3 | I-V plots and power exponent gamma | done |
| 4 | Pulse switching data | in progress |
| 5 | Derive the two-state ODE (removes the implicit Vm/I loop) | done |
| 6 | Implement the model and `simulate()` with `solve_ivp` | done |

## What is in the repository

| Path | Purpose |
|---|---|
| `data/` | Measurement files (I-V sweeps and pulse switching data), unmodified |
| `config.py` | Paths and shared constants |
| `data_tools.py` | Loading and plotting of the measurement data (see below) |
| `model.py` | Compact memristor model (task 6): `G`, `xdot`, and `simulate(t, V, p)` |
| `ODE_derivation.md` | Task 5: derivation of the two-state ODE for the memristor model |
| `check_model.py` | Task 7 gate: published 50 um parameters vs. `IV_data_50um.csv` |
| `requirements.txt` | Python libraries |

### model.py (task 6, on top of the task 5 derivation)

The core memductance `G(x, Vm)`, the state rate `xdot(x, Im, p)`, and `simulate(t, V, p)`,
which drives the model with a sampled voltage waveform and returns the state and current,
using `scipy.integrate.solve_ivp` (`method='BDF'`, since the circuit time constant `Rs*Cs`
is nanoseconds while the state dynamics run over ms–s). Parameters are passed as a
dictionary (`P50` holds the published 50 um values), never as module globals, so
different devices can be simulated side by side. See `ODE_derivation.md` for how the
two-state system was obtained.

### check_model.py (previews the task 7 gate)

Run `python check_model.py` from the repository root. With nothing fitted, the
published 50 um parameters should reproduce `IV_data_50um.csv` at R² ≈ 0.997 and an rms
log-current error of about 0.09 decades, which is the accuracy the device is known to
reach. This is the group's shared "my code works" gate before any fitting is attempted
— the full task 7 comparison (20 um device, pulse data, plots) is separate.

### data_tools.py

| Function | What it does |
|---|---|
| `load_iv(path)` | Reads an I-V file and returns time, voltage and current. |
| `power_exponent(t, V, I)` | Local power exponent gamma = d ln I / d ln V, computed in time with a Savitzky-Golay smoothed current. Points are set to NaN where the derivative is unreliable: small voltage or current, a nearly constant voltage, and around turning points. |
| `cycle_index(V)` | Assigns each sample to a sweep loop by finding the troughs of V and keeping only the ones at the rest level. |
| `plot_iv(t, V, I)` | I-V plot with one colour per loop and direction arrows, plus voltage and current against time. |
| `plot_gamma(t, V, I)` | gamma against sqrt(abs(V)) (Acha representation), positive and negative voltage in different markers, with reference lines at 1, 1.5 and 2. |


## Data

| File | Content |
|---|---|
| `IV_data_50um.csv` | I-V sweep, 50 um device |
| `IV_data_20um.csv` | I-V sweep, 20 um device |
| `Reset_switching_dynamics_3V.txt` | Reset pulses at 3 V, current read at 1 V after each pulse |
| `Set_switching_dynamics_-1_75V.txt` | Set pulses at -1.75 V, current read at 1 V after each pulse |

## References

[1] Schroedter et al., "SPICE Compact Model for an Analog Switching Niobium
Oxide Memristor", IEEE MOCAST, 2022,
https://doi.org/10.1109/MOCAST54814.2022.9837726

[2] Acha, "Graphical Analysis of Current-Voltage Characteristics in Memristive
Interfaces", Journal of Applied Physics 121(13), 134502, 2017,
https://doi.org/10.1063/1.4979723