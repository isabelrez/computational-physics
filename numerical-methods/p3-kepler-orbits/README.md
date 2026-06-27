# P3 — Kepler Orbits

Determines the orbit of a comet around the Sun. Uses **bisection** to locate the
extrema of the orbital distance, and the **Newton–Raphson** method to solve Kepler's
equation for the eccentric anomaly at successive times, reconstructing the trajectory.

**Concepts:** root finding (bisection, Newton–Raphson), convergence tolerances,
double precision, applying numerical methods to a real physical orbit.

**Run:**
```bash
gfortran P3-kepler.f90 -o p3 && ./p3
```
