# P2 — Trajectory of a System

Computes the position of a system as a function of time using a dedicated subroutine,
and writes the time series to a file for plotting. Uses a COMMON block to share data
between the main program and the subroutine.

**Concepts:** subroutines, time stepping, data output, gnuplot visualization.

**Run:**
```bash
gfortran P2-trajectory.f90 -o p2 && ./p2
```
