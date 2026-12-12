# Exact finite projection check

Predeclared fixtures concern the finite quadratic-character statement, not the asymptotic prime-pair sampling probability and not a factoring target.

1. One row H=65=5*13, private primes (5,13), P=8*5*13=520.
   Test J=1,2,4,8,5,13,65,25,7,16,520.
2. Two rows H1=195=3*5*13 and H2=1479=3*17*29, with private
   pairs (5,13),(17,29) and shared residual prime 3.
   P=8*3*5*13*17*29=769080.
   Test J=1,2,4,8,3,5,13,17,29,85,65,493,780,5916,32045,25,7,16,P.

Enumerate all units modulo P and evaluate Jacobi symbols independently by the Euclidean algorithm. Check all target sign vectors, including all-plus and all-minus. Compare each projection to gcd(P,J) with the exact F2-character restriction rank: codimension d predicts uniform density on a fraction 2^-d of the unit residues and TV=1-2^-d.

For J not dividing P, also enumerate the periodic lifts to lcm(P,J), and check the same projected law against uniform residues subject only to being units modulo gcd(P,J). Separately record the canonical [0,P) representative's projection; it is not assumed to have that law.

Construct a known multiplicative toggle per row, using a nonresidue at one private prime and residue 1 at every other prime and modulo 8. Correct every unit word to each target sign vector. Check that every target unit has exactly 2^(number of rows) preimages. This verifies the full conditioned sampler algebra.

No primes here are hidden; no N is factored. The synthetic private primes need only be 1 modulo 4; they do not model the original pool's 5 modulo 24 sampling distribution. No fixture, modulus or sign vector will be changed after outcomes.
