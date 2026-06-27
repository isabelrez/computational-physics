# P7 — Simple Pendulum (ODE Solvers)

Solves the equation of motion of a simple pendulum using the **Euler** and **improved
Euler** methods, for both small and large oscillations. Studies the phase space, energy
conservation (kinetic, potential and total) and the convergence of each method as the
time step is refined.

**Concepts:** ODE integration (Euler, improved Euler), phase space, energy conservation
as an accuracy check, convergence with step size.

**Run:**
```bash
gfortran P7-pendulum.f90 -o p7 && ./p7
```
