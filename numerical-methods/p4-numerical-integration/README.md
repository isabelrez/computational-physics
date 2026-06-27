# P4 — Numerical Integration

Computes the area enclosed by a comet's elliptical orbit using **composite trapezoidal**
and **Simpson** integration rules, and studies how the error of each method scales with
the step size, comparing against the exact analytical value.

**Concepts:** numerical integration (trapezoidal, Simpson), error/convergence analysis,
external functions, double precision.

**Run:**
```bash
gfortran P4-integration.f90 -o p4 && ./p4
```
