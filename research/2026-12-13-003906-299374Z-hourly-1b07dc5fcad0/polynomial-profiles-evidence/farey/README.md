# Farey clearance controls

farey.py implements the bare-input search using Python integers and FLINT modular polynomial arithmetic through python-flint. clearance.md gives its proof and finite scope. For the two registered deterministic streams, run the following commands in this directory.

~~~~sh
python3 -B check.py | cmp - results.json
python3 -B nonrational_center.py | cmp - nonrational-center-results.json
~~~~

protocol.md prescribes the first stream. nonrational-center-protocol.md states the observed thin-line regime and registers the second 150-bit test. The first stream is retained unchanged. No factor is supplied to search. The public factor-or-clear contract admits verified factors from enlarged ranges. The standalone code tests both general composites and semiprimes. In the main sampler theorem, discovery of a proper divisor determines both primes by the distinct-semiprime promise.

For prior project context, the square product/remainder tree for two affine coefficients appears in the workspace research record *Two affine interval marks of one critical quadratic value*. That method did not use the area of the short Farey window after unimodular reduction.
