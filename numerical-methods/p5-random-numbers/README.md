# P5 — Random Numbers and Distributions

Generates random samples drawn from given probability distributions (including via the
Box–Müller method), builds normalized histograms, and compares them against the exact
distributions. Also estimates statistics (mean, variance, standard deviation) and checks
normalization through numerical integration.

**Concepts:** pseudo-random number generation, sampling distributions, normalized
histograms, descriptive statistics, Simpson integration for normalization checks.

**Run:**
```bash
gfortran P5-random.f90 -o p5 && ./p5
```
