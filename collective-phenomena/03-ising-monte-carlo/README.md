# Stage 3 — Metropolis Monte Carlo Simulation

The full simulation of the 2D Ising model, developed in progressive versions.

| File | What it does |
|------|--------------|
| `MC1-basic.f` | Metropolis algorithm with parameters fixed in the code |
| `MC1-optimized.f` | Adds a precomputed table of acceptance probabilities `W(ΔE)` to avoid recomputing exponentials |
| `MC1-parametrized.f` | Reads size, temperature, number of steps and seed from the command line; names output files automatically |
| `MC2-thermodynamics.f` | Fixed-temperature run: discards thermalization steps, takes decorrelated measurements, averages over several seeds, computes averages and fluctuations |
| `MC3-temperature-sweep.f` | Sweeps temperature to compute ⟨E⟩, ⟨\|M\|⟩, specific heat (C_v) and susceptibility (χ), revealing the ferromagnetic phase transition |

The three `MC1` versions show a deliberate optimization path: correct first, then fast,
then usable from the command line.

**Concepts:** Metropolis algorithm, Markov chains, Boltzmann sampling, thermalization,
autocorrelation between measurements, averaging over seeds, thermodynamic observables,
phase transitions.

**Run (example, parametrized version):**
```bash
gfortran MC1-parametrized.f -o mc1
./mc1 48 2.27 3000 234567   # L, temperature, steps, seed
```
