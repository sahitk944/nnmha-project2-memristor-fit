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

## What is in the repository

| Path | Purpose |
|---|---|
| `data/` | Measurement files (I-V sweeps and pulse switching data), unmodified |
| `config.py` | Paths and shared constants |
| `data_tools.py` | Loading and plotting of the measurement data (see below) |
| `ODE_derivation.md` | Task 5: derivation of the two-state ODE for the memristor model |
| `requirements.txt` | Python libraries |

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