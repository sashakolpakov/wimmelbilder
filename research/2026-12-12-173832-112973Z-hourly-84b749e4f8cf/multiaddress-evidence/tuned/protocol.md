# Tuned small-unit receiver controls

Execution note: the initial run stalled before any fixture because the prime-search helper advanced an even starting candidate by two. It was stopped and the helper corrected to advance by one to the first odd candidate; the cases, seeds, and assertions below are unchanged.

Registered before running. These are forward-law/receiver checks using known native primes for grading. They do not implement an unfactored conditional measurement supplier.

Use (n,p)=(25,5),(35,5),(49,7),(77,7),(125,5),(143,11),(385,5), and C the first prime above n^3. Let b=[-C/2]_n and k=(C+2b)/n. Verify b is a unit, 0<k<C, and r(t)=[2 k^{-1}t]_C. The exact phase is q t/C -(1+2b/C)W/p; the denominator is p, not 2p.

For the listed small fixtures, enumerate all triangular W atoms and t=0,1,2,3,floor(C/4),floor(C/2), and nearest(C/2^j) for 2<=j<=bitlength(n). Check exact exponents, certified characteristics, amplitude >=4/pi^2, its positive phase, all correct-prefix semicircle success probabilities, strict central-jitter bounds, and the central mass >3/4. Record a noncentral endpoint where a single hard bit fails, if present.

Use seeds 17,29,43. The soft Monte Carlo receiver uses 512 independent true records per component and bit, with certified lazy Bernoulli coins. The hard receiver tests both one shared W for the whole adaptive path and fresh W with 65 independent hard reports per majority decision. All outcomes, including failures, are reported.

For the preexisting 239-bit fixture p=664613997892457936451903530140184963, q=996920996838686904677855295210326351, generate C as the first prime above n^3. Verify the characteristic and soft recovery with certified complex balls at all dyadic addresses. Certify every central W simultaneously by affine range bounds. Run 16 true shared-W hard paths from seeds 1000,...,1015 and one independent-record hard path using 129 reports per bit, seed 20261212. No factors are inferred or supplied by these graders. The same-W and independent-record contracts are distinct.
