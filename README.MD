# Hybrid Miller–Rabin Primality Tester

This is a hybrid deterministic–probabilistic implementation
of the Miller–Rabin primality test.

## Features

- Small-prime prefiltering
- Adaptive primorial prefiltering using precomputed primorials
- Euclidean algorithm for greatest common divisor computation
- Deterministic acceptance of sufficiently small prefiltering survivors
- Variable-length deterministic test base sets
- Bitwise decomposition of n - 1
- Early modular residue rejection
- Configurable probabilistic testing
- Injectable random number generator

The implementation is self-contained, requires no third-party
runtime dependencies, and does not rely on the Python math module.

## Ideas

- https://en.wikipedia.org/wiki/Miller-Rabin_primality_test
- https://www.ams.org/journals/mcom/1993-61-204/S0025-5718-1993-1192971-8/S0025-5718-1993-1192971-8.pdf
- https://arxiv.org/pdf/1509.00864
- https://miller-rabin.appspot.com/