# Moving three images on a cubic two-torsion fibre

The input-dependent determinant returned an ordinary 46-bit split that all its simpler controls missed on the same input. On **44,115,227,104,391 = 6,223,727 × 7,088,233**, the two determinant addresses were 773 and n+370. Both were chosen from the prewritten search. At the recovered prime the three powered images were distinct before the determinant test, and remained distinct separately at the two column exponents and at their difference. The translated rank section detected a genuine three-image linear dependence. The hard, historical and size-matched cohorts each yielded **0/28** at all three tested schedules.

## Three images from one Cayley map

For f(X)=X³−3X+a the roots are the three nonzero two-torsion abscissas of the Weierstrass curve. The signed discriminant is Δ=27(4−a²). Selecting Jacobi(Δ,n)=−1 makes Frobenius a transposition at one prime and even at the other. After checking both f(c),f(−c) and 2c for a gcd, choose U=(c+X)/(c−X) in the cubic algebra. The same SHAKE-derived numerical c and three clocks B, B(n−1), B(n+1), B=lcm(1,…,4096), serve both the cubic test and a matched one-dimensional torus with h²=Δ. The latter has native orders dividing r+1 and s−1 on the odd/even Frobenius axes. Any common divisor of r+1 and s−1 divides n+1. Both shifted cubic clocks cost one additional binary power of U^B followed by a multiplication. [Original freeze](cubic-rank-cayley-manifest.json) and [modulus-only worker](cubic-rank-cayley.py)

Write z=u+vX+wX² for one powered image. Over a native field the rank of the coefficient columns 1,z,z² equals the number of distinct conjugate values. Taking their determinant in the basis 1,X,X² gives v³−3vw²+aw³, since (z_i−z_j)/(X_i−X_j)=v−wX_k for the third root. The index gcd detects rank at most two. Taking gcd(n,v,w) separately detects rank one. Compare both with the norm endpoints z=±1 on the same cubic and on the simpler torus.

| Cohort | Inputs | Cubic rank split | Cubic endpoint split | Torus endpoint split | Rank split missed by both endpoint tests and setup |
|---|---:|---:|---:|---:|---:|
| Historical | 28 | 0 | 0 | 0 | 0 |
| Hard challenges | 28 | 0 | 0 | 0 | 0 |
| Size-matched generated | 28 | 0 | 0 | 0 | 0 |
| Previous ordinary small | 48 | 27 | 23 | 14 | 3 |
| Independently generated 27–34-bit prime controls | 12 | 1 | 1 | 3 | 0 |
| Smooth-successor structured | 4 | 0 | 0 | 0 | 0 |

Setup separately split the sanity input 247 and one of the 48 small controls. On small-35, -36 and -38 the native degrees on the splitting axis were 1+2 with exactly two values, and the opposite side was an irreducible cubic with three values. The independent native grader verified 714 ranks and all 441 public index forms. The three clocks together took 3.99 process CPU seconds on the hard panel. [Per-input stream](cubic-rank-cayley-rows.jsonl) and [native grade](cubic-rank-cayley-grade.json)

For a uniformly random numerical center C at a known prime r, the ratio for two different roots x,y is (C+x)(C−y)/[(C−x)(C+y)]. Every prescribed nonzero ratio has at most two legal preimages. At type 111 take three pair representatives of order dividing r−1; at type 12 take the conjugate pair (order dividing r+1) and one linear/quadratic mixed pair (order dividing r²−1), since the other mixed pair is its Frobenius conjugate. Type 3 has one representative, of order dividing r²+r+1 by its norm to the base field. If its conjugates collide, all three agree. In a group of order s the two shifted clocks can kill at most g₊+g₋−gcd(g₊,g₋) different values, with g±=gcd(s,B(n±1)); they include the baseline. Allow seven forbidden centers, sum the two-preimage bounds over the indicated pair representatives at both primes, and cap at one per input. On the 28 historical products this bounds the expected number of inputs split by setup or rank under the uniform-center model by 5.37×10⁻²⁷. On the 28 size-matched controls it is below 4.40×10⁻¹²⁹. The actual center is the prescribed hash. This bound is for the primary rank test. [Exact-integer probability grader](cubic-rank-cayley-grade.py)

## Two exponent addresses

Let h_i be the complete homogeneous symmetric polynomial in the three powered images z₁,z₂,z₃, with h_0=1 and h_{−1}=h_{−2}=0. The characteristic polynomial coefficients give its three-term recurrence. For i<j the determinant of 1,z^{i+1},z^{j+1} equals the original index form times

    h_i h_{j−1} − h_{i−1} h_j.

Indeed the coefficient of T² in T^{k+2} reduced modulo the monic characteristic cubic is h_k. The coefficient of T is h_{k+1}−e₁h_k, where e₁ is the trace. Taking the two-by-two coefficient determinant gives the displayed expression. The original index form converts column coordinates from 1,z,z² to 1,X,X². This proof also explains the derivative information retained by the divided expression when the original index vanishes at a prime.

A sweep evaluates actual projective addresses (h_i:h_{i−1}). A unit denominator permits batch inversion. On a single window, evaluating the derivative of the product of distinct affine factors detects every possible proper collision. Across two windows, evaluate the right polynomial at each left address and use its derivative wherever that address occurs on both sides. A nonunit is descended to its actual pair. A mixed nonunit chart falls back to the two-by-two determinants. On the quadratic comparator the three eigenvalues are 1,v,1/v. If v differs from ±1, its elementary formula for h_k shows the local determinant vanishes precisely when v^s=1 for s∈{i+1,j+1,j−i}. These scalar checks were independently evaluated on regular comparator hits.

| Section | Previous 48 small, cubic / torus | Previous 12 larger small, cubic / torus | Each large cohort, cubic / torus |
|---|---:|---:|---:|
| Divided, 1≤i<j≤512, all three baseline clocks | 16 / 0 | 1 / 0 | 0 / 0 |
| Same, with three distinct initial images on both axes | 1 / 0 | 1 / 0 | 0 / 0 |
| Divided, 1≤i≤1024 and n+1≤j≤n+1024, one B clock | 28 / 14 | 1 / 5 | 0 / 0 |
| Same, with three distinct initial images on both axes | 4 / 0 | 1 / 2 | 0 / 0 |

The translated experiment tested 1,048,576 pairs per source and input with valid setup. The inputs and budgets were frozen before scoring. The runs process every valid clock. All 45 short-window and 48 translated positive addresses were verified by independent binary powers, including a separate comparison of their raw and divided gcds. In the 46-bit example f=X³−3X+3, c=5,630,635,930,711, the initial cubic determinant was a unit, and all endpoint and chart gcds were units. On the two native fields the actual determinant of 1,z^774,z^{n+371} had gcd 6,223,727 with n. On the recovered field no pair of images collided at any individual exponent 1,774,n+371, or n+371−774. The complete torus search and short-window search missed this factor on the input. Across all tests including verified guards and the ordinary comparator, there were 34/48 and 7/12 small inputs split, 0/28 in each large cohort, and 0/4 among the structured high-bit controls. [Short-window measurements](cubic-schur-sweep-grade.json), [translated measurements](cubic-schur-translated-grade.json), [independent verifier](cubic-schur-grade.py)

## A planted high-bit three-image dependence

A separate fixed-chart test on f=X³−3X+3 and center 2 produced a 957-bit balanced control. Here U=(-1+8X+4X²)/5. Precompute A^i=a_i+b_iX+c_iX² for A=5U and 1≤i≤128. For 1≤i<j≤128 the public integer G=b_i c_j−b_j c_i tests whether the three columns 1,U^i,U^j become dependent. The [generation protocol](cubic-schur-planted-protocol.md) excludes primes supporting a simpler pairwise collision at any of 1,i,j,j−i and excludes cubic and matched-torus endpoints. It took the first eligible 464- to 1,536-bit residual prime and a deterministic independently proposed cofactor with the opposite discriminant character.

Probe 4,365, the pair (87,94), supplied a proven 479-bit prime p; the other prime also has 479 bits. On receiving their product alone, the cubic worker found exactly one proper gcd among all 8,128 pairs, at that probe. Over p the cubic is irreducible. The three conjugate values remain distinct at all four powers 1,87,94,7, yet U^94=α+βU^87 for explicit native scalars α,β. Over the cofactor the cubic has type 1+2 and the columns remain independent. This verifies a large three-image cancellation without pairwise torsion at the four written powers. The fixed integer-G comparator found the identical single divisor, taking 0.030 process CPU seconds against 0.101 for the cubic sweep. The input was chosen by G, with B=1 and center 2; it contributes no split to the hash-centered or hard panels. [Constructed control and factor](cubic-schur-planted.json), [direct field grade](cubic-schur-planted-grade.json), [ordinary integer comparator](cubic-schur-planted-integer.json)
