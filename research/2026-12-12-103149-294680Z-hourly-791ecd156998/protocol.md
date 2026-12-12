# Independent exact CRT product-noise controls

Declared before writing or executing the checker, 2026-12-12.

Use n=15,35,77 with prime pairs (3,5),(5,7),(7,11), and test both ordered native orientations for each pair. All arithmetic and probabilities are exact integers or fractions. These small known factorizations are fixtures for checking laws, not a factorization performance test.

1. Enumerate every ordered X,Y modulo n and count XY. For each of the four calibrating centers (A,B)=(1,0),(0,1),(1,1),(0,0), form the literal CRT center C=A mod p, B mod q and translate the enumerated histogram. At every z compare its probability with the stated product density.
2. For each such z enumerate a uniform T modulo n and compare the mean of (1[p does not divide T]+1[z=A mod p])(1[q does not divide T]+1[z=B mod q]) with n times the direct probability. This tests the expectation identity; the eventual manuscript supplies the factor-free implementation.
3. Check all canonical half-open intervals [a,b), 0<=a<=b<=n, against the absolute discrepancy bound 3/n. Record the largest exact discrepancy.
4. At every prefix endpoint verify n times P10+P01-P11-P00 equals the count of the two mixed CRT idempotents minus the count of known endpoints 0,1. Add those known endpoints and binary-search the first mixed point. Its gcd must be a proper divisor.
5. Perturb each of the four probabilities independently by either sign of the public dyadic error 2^-ceil(log2(16n)); check all 16 error patterns at every prefix. Nearest-integer recovery of the mixed difference must remain exact. This is an algebraic oracle-error test, not an empirical estimator.
6. Repeat the exact four-corner mixed-difference identity with the disjoint coordinate rectangles {0,r} x {3r,4r} for r=2 and r=-1 modulo n, comparing with their four literal CRT centers. No recovery interpretation is asserted for this last control.

The script will use only the Python standard library, write a sorted JSON report to stdout, and raise on any failed comparison. The report will disclose operation counts and every fixture. No large arithmetic targets, random simulations, Git changes or manuscript edits are included.
