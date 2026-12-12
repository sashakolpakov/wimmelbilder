# Independent conic discussion evidence receipt

Reviewer: arithmetic_support_structure. Date: 2026-12-12.

PASS under the frozen registration SHA-256 `bea57ff134dcce4ed840f90151d54fb82d5467b8a446d1bab2f525a434274283`. The registration was written before the implementation and run. No registered case was omitted or amended after seeing results. The first run and fresh replay were both successful and byte identical.

The local count is [p-2-i*chi_p(-1)-j-ij]/4. For p>=11 every category has probability at least 1/6, so all sixteen independent global seed assignments are simultaneously correct with probability at least 36^-16. The exact fixture probabilities are saved in the JSON; no Monte Carlo estimate of this setup event is used.

The projective parametrization passes for all 264 unit-site seeds at 11*13 and 13*17. All 68,544 primitive directions have constant phi(n) representation multiplicity; the two local infinity charts are retained separately and include mixed global charts. The 58,212 second-intersection computations yield 38,688 accepted conic points, exactly sixteen per numerical X in the prescribed native class for each seed. Tangents correctly return the seed point; rejecting nonunit denominators and coordinates loses no admissible finite point. The 512 category tickets, residual nonnegativity checks and final class-weighted uniform numerical law all pass.

The conditional inference is exact: for each fixed correctly labelled seed the returned X law depends only on its category, not on the seed itself. Thus fresh rows are independent with the true assigned labels on the all-correct setup event. The implementation does not identify that event and does not supply hidden labels without it. Incorrect assignments remain mechanically terminating; a reduction must verify its final candidate. The tested law is conditional on unit sites and on the distinct-prime semiprime promise.

Only reference routines know p,q. The actual conic map uses public arithmetic, gcd and unit inversion. The category routine obtains a factor solely on its own public dyadic trial-search branch. Trial division and enumeration are disclosed finite backends rather than a performance claim.

The six-file inventory is public-clear for the parent-authorized discussion supplement. `manifest.json` binds the final source and exact JSON; no manuscript or Git action was created by this audit.
