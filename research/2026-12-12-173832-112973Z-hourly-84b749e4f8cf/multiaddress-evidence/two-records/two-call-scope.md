# Independent two-record Fourier check

Run `python3 -B two_calls.py` and compare stdout with `two-results.json`. This is a post-derivation check of the two-independent-record identity. It uses the first prime above the cube of each of five small odd native inputs, the complete unit multiplier set, and four prescribed addresses per input. The five native least primes are used in grading. All 984 multiplier/address cases use independent offset laws for the two calls. The preceding shared-offset law would have a different envelope.

The checker sums the triangular collision weights as exact fractions, verifies its closed formula, and compares the two frequency calculations and their predicted address rotation with ordinary binary floating-point complex exponentials. It checks the additive error against an explicit multiple of n/C. The exact dependence and asymptotic bound are proved in the manuscript. The code does not estimate an unknown cofactor or benchmark a factoring method.
