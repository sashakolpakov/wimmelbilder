# Separate preregistered narrow-front representation control

Date: 2026-12-12. The preceding wide-front protocol, program and successful results are frozen and unchanged. This addendum is written before the narrow control is run.

Use the same A, D0, candidate rejection rules and exact 26/25 mesh checks. Change only the stopping rule to D^3>=A^3*n and the cap to floor(n^(2/5)); R is the minimum of floor(D/(2A^2)) and floor(floor(n^(2/5))/D). Use one declared native fixture: the product of the first certified primes at or above 2^128+101, 2^128+10001, and 2^128+50001. Use seed 2026121217. All known native factors belong only to the validation side.

After constructing the front, sample ell in the same inclusive fixed-relative interval and form k=D*ell, w=n*k. Check D<=n^(2/5), D>=A*n^(1/3), fresh prime squarefreeness and the central mesh at every step. Compute the exact first cutoff using the known full factorization and verify positivity and a proper native gcd.

Independently iterate d=u*v with u|k and v|n. For every unordered pair with d+e<=2t verify the dichotomy u<=D or u>=ell; verify the exact bound min(v,n/v)^5 <= 3^5*n^2, i.e. the smaller native operand is at most 3*n^(2/5). Record representation counts, both sides of the dichotomy, the largest observed smaller native operand and the smallest known-factor half-sum. This checks representation and constants on one fixture, not the asymptotic bad-mass estimate or a lattice recovery implementation. No new scalar solver is claimed.

If an unexpected proper-gcd exit or other assertion occurs, preserve the output and report it; do not replace the input post hoc.
