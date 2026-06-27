# Stage 1 — Random Numbers and Lattice Setup

The building blocks for the Ising simulation.

- **`P1-random-numbers.f`** — generates uniform random numbers in (0,1) with the
  Mersenne Twister, computes their mean and standard deviation, and maps them onto
  integer lattice sites.
- **`P1-lattice-config.f`** — initializes a 2D lattice with randomly oriented spins
  (+1 / −1) and writes the configuration to a file.
- **`P1-lattice-magnetization.f`** — same random lattice, now also computing its total
  magnetization.

**Concepts:** pseudo-random number generation, basic statistics, 2D lattice
initialization, magnetization.
