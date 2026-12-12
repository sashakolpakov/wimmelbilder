# Finite comparisons for affine Jacobi shifts

This protocol was fixed after proving the asymptotic statements and before computing the following numbers.

* On N=15,35,105, check the exact affine reproducing identity on every native sign atom and all unit offsets h, with a in {1,2} whenever coprime to N. For the same N and each pair c,d in [1,5] with cd(c-d) a unit, verify both local two-shift coefficients by direct enumeration, including the projective elliptic point count.
* On N=143,323,1073,2021 with ordered primes, enumerate all units. Compute the exact Gram matrix of the five products 1, J, Z1, Z2 and Z1Z2. Solve the normal equations over rationals for the projection of the hidden sign X, verify its residual annihilates all five columns, and record the dual lower bound on mean absolute loss, divided by the exact public upper bound 1/sqrt(p).
* For the same four inputs evaluate the fixed transcript (J,Z1,Z2,Z3) and a three-step adaptive tree: at step j=1,2,3 query shift 2j−1 if the previous sign is +1, otherwise 2j, starting from J and stopping at the first zero. Compare exact signed counts inside each output cell against the median-loss identity, both on the genuine zero-inclusive data and on paths without zeros. Report optimal normalized losses for these finite examples; the asymptotic statements do not assert that the small fixtures give loss one.
