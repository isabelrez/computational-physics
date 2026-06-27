# Numerical Methods

Foundational numerical techniques implemented in Fortran and applied to physical
systems. Each method is coded from scratch rather than relying on external libraries,
with attention to accuracy, convergence and validation against known results.

| Folder | Topic | Methods |
|--------|-------|---------|
| [`p1-sums`](./p1-sums) | Series and file I/O | Loops, functions/subroutines, asymptotic behaviour |
| [`p2-trajectory`](./p2-trajectory) | Trajectory of a system over time | Subroutines, time stepping, data output |
| [`p3-kepler-orbits`](./p3-kepler-orbits) | Kepler orbits of a comet | Bisection, Newton–Raphson root finding |
| [`p4-numerical-integration`](./p4-numerical-integration) | Area under a curve (comet ellipse) | Trapezoidal and Simpson integration, error analysis |
| [`p5-random-numbers`](./p5-random-numbers) | Sampling probability distributions | Random number generation, normalized histograms, statistics |
| [`p7-pendulum-odes`](./p7-pendulum-odes) | Dynamics of a simple pendulum | Euler and improved Euler ODE solvers, energy conservation |

Written in Fortran (`.f90`), with gnuplot used for plotting the results.
