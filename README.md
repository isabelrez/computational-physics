# Computational Physics

Numerical simulations and computational methods developed during my Physics degree
(Fundamental track) at the University of Barcelona. All code is written in **Fortran**,
with **gnuplot** used for visualization.

The repository is organized into two parts:

## [`numerical-methods/`](./numerical-methods)
Core numerical techniques implemented from scratch: numerical integration,
root finding, ordinary differential equation solvers and random number sampling,
applied to physical systems (planetary orbits, the pendulum, equations of state).

## [`collective-phenomena/`](./collective-phenomena)
A complete Monte Carlo study of the **2D Ising model** and its phase transition,
built up step by step — from random number generation and lattice setup to the
full Metropolis algorithm and the extraction of thermodynamic observables across
temperature.

---

### About this code
These are academic projects. The emphasis is not only on writing the code but on the
reasoning behind it: choosing an appropriate numerical scheme, controlling its accuracy
and convergence, and validating the results against known analytical or theoretical
values. Each folder contains its own README explaining what the program does.

### Tools
- **Fortran** (`.f` / `.f90`) — all simulations and numerical routines
- **gnuplot** — plotting and visualization of results
- **Mersenne Twister (mt19937ar)** — pseudo-random number generator used in the
  stochastic simulations

### How to compile
Any program can be compiled with a standard Fortran compiler, e.g.:
```bash
gfortran program.f90 -o program
./program
```
