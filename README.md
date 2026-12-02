# p-GaAs / n-AlGaAs Heterojunction Band Diagram

A short Python script that computes and plots the equilibrium (and biased) energy band diagram of an abrupt p-n heterojunction between p-GaAs and n-AlGaAs using the depletion approximation.

## Features

- Built-in potential, depletion widths and potential drops on both sides
- Band offsets ΔEc and ΔEv from electron affinities and band gaps (Anderson's rule)
- Piecewise-parabolic electrostatic potential across the depletion region
- Band diagram plot (Ec, Ev, EF) saved as a PNG file
- Optional applied bias V

## Requirements

- Python 3.8+
- NumPy
- Matplotlib

## Usage

The script prints Vbi, xn and xp, and saves `heterojunction_bands.png`.
To plot several bias voltages, change the call in `main`:

## Model and parameters

| Parameter | n-AlGaAs | p-GaAs |
|-----------|----------|--------|
| Eg, eV | 1.80 | 1.424 |
| Electron affinity χ, eV | 3.74 | 4.07 |
| Dielectric constant ε | 12.2 | 12.9 |
| Doping, cm⁻³ | Nd = 1e17 | Na = 1e16 |
| Effective DOS, cm⁻³ | Nc = 6e17 | Nv = 9e18 |

Results at T = 300 K, V = 0:

- Vbi ≈ 1.53 V
- ΔEc ≈ 0.33 eV, ΔEv ≈ 0.05 eV
- xp ≈ 445 nm, xn ≈ 45 nm

## Limitations

The depletion approximation neglects free carriers in the space-charge region. Near the interface on the p-side, Ec drops below EF, which means a real device would form an electron accumulation layer there. For accurate results, use a self-consistent Poisson (or Poisson–Schrödinger) solver.
