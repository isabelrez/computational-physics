# Collective Phenomena & Phase Transitions

A step-by-step Monte Carlo study of the **two-dimensional Ising model**, the canonical
model for understanding phase transitions in statistical physics. The project is built
incrementally: each stage adds a piece, ending in a full simulation that recovers the
ferromagnetic phase transition and its thermodynamic observables.

The Ising model represents a lattice of spins that can point up or down and interact
with their neighbours. Although a single spin is unpredictable, the collective behaviour
of the system is well defined and, below a critical temperature, becomes spontaneously
ordered. Simulating it requires sampling an enormous space of configurations, which is
done here with the **Metropolis Monte Carlo algorithm** (a Markov chain that samples
states according to the Boltzmann distribution).

## Structure

### [`01-random-and-lattice`](./01-random-and-lattice)
Building blocks: generating uniform random numbers (Mersenne Twister) and computing
basic statistics; initializing a random spin lattice; and measuring its magnetization.

### [`02-energy-magnetization`](./02-energy-magnetization)
Computing the energy of a spin configuration using periodic boundary conditions —
the quantity the Monte Carlo dynamics will later minimize on average.

### [`03-ising-monte-carlo`](./03-ising-monte-carlo)
The full Metropolis simulation, in three progressive versions plus the production runs:

| File | What it does |
|------|--------------|
| `MC1-basic.f` | Metropolis algorithm, parameters fixed in the code |
| `MC1-optimized.f` | Same, but with a precomputed table of acceptance probabilities `W(ΔE)` for speed |
| `MC1-parametrized.f` | Reads parameters (size, temperature, steps, seed) from the command line and writes output files automatically |
| `MC2-thermodynamics.f` | Computes averages and fluctuations at a fixed temperature: thermalization, decorrelation between measurements, averaging over several seeds |
| `MC3-temperature-sweep.f` | Sweeps temperature to obtain ⟨E⟩, ⟨\|M\|⟩, specific heat and susceptibility, revealing the phase transition |

The progression from `MC1-basic` to `MC1-parametrized` reflects a real optimization
process: first make it correct, then make it efficient, then make it usable.

Written in Fortran, using the Mersenne Twister (mt19937ar) random number generator.
