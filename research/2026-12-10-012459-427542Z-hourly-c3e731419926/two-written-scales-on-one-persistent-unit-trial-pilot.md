# Two written scales on one persistent unit-trial pilot

Fix two positive binary integers \(m_1,m_2\) before a session. The native unit-trial experiment has an exact sampler for arbitrarily many requests at either scale in any adaptive order. Both streams of words retain the same finite pilot, even when the scales exceed its mesh size. The algorithm tests progressively shorter distances to a half-circle boundary. At each refinement it either certifies a bound for both phase errors or obtains the factors it needs to compute the phases themselves.

Let \(n\ge3\) be odd, \(L=\lceil\log_2(2n)\rceil\), \(M\asymp n^{3/2}\) even with fixed known bounds, \(P=4M\), \(N=M^2\). Supply a positive binary mesh denominator \(J\). A uniform unit modulo \(n\) equals one with probability \(1/B\), \(B=\varphi(n)\). Retain a uniform integer \(U\in[JN,2JN)\) and put \(X=U/J\). Each requested positive scale \(r\) uses fresh trials to form
\[
 D=1+\operatorname{Bin}(\lfloor r^2X\rfloor,B^{-2}),\qquad
 H_r=2r^2N+1,\qquad K_r=5^{16}\bigl(16nrP(4H_r+1)\bigr)^8 .
\]
On a fresh rate-\(1/B\) waiting path with success times \(W_j\), the four bits report \(W_j\le j(n+1)\) and \([W_j]_{rP}<rP/2\) at \(j=K_r+iD,\ 0\le i\le3\). The binomial counts model pairs of independent unit trials. [Definition and uniform physical comparison](native-unit-trials-and-finite-pilot-factor-recovery.md)

**Theorem.** Put \(S=\lceil\log_2(2nJ(1+m_1)(1+m_2))\rceil\). For a stopping time of \(K\) requests at either written scale, the expected bit work is at most \((1+\mathbb E K)\operatorname{poly}(S)\), in addition to the caller's computation. There is also a sampler for requests specifying signed integers \(a,b\) with \(r=a m_1+b m_2>0\). Writing \(w_i=|a_i|+|b_i|\) at request \(i\), its bound is
\[
       \operatorname{poly}(S)+
       \mathbb E\sum_{i=1}^{K} (1+w_i)\operatorname{poly}(S+\log(2+w_i)).
\]
The two written scales may coincide. Neither a bound on the number of visits nor a numerical upper bound on the two scales is needed. The output consists of the four physical bits at each requested scale.

## One pilot rounding for every refinement radius

Write \({\bf m}=(m_1,m_2)\), and, for the mathematical coupling, \(q_0=JPB\). Choose \(v\) uniform on \([1,2)\), and independent \(A,E\) uniform on \([0,1)\). Select the block of \([JN,2JN)\) containing \(JNv\) after cutting at the multiples of \(q_0\). On a clipped block \([l,h)\) put \(U=l+\lfloor(h-l)E\rfloor\). On a full block with left endpoint \(h\), use the following rounding rule:
\[
 \Lambda=\mathbb Z^2+\mathbb Z{\bf m}/q_0,\qquad
 \Gamma=\Lambda^\vee=\{z\in\mathbb Z^2:q_0\mid z\cdot{\bf m}\}.
\]
Compute a deterministically reduced two-dimensional \(3/4\)-LLL basis \(b_1,b_2\) of \(\Gamma\) and let \(c_1,c_2\) be the dual basis of \(\Lambda\). Fix tie choices in the integer basis algorithm. The same basis is used at all radii. Define
\[
    R(x)=\sum_{j=1}^2 c_j\lfloor b_j\cdot x+1/2\rfloor,\qquad
    y=R({\bf m}A)\pmod{\mathbb Z^2}.
 \tag{1}
\]
This map satisfies \(R(x+t)=R(x)+t\) for every \(t\in\Lambda\). Shifting the uniform \(A\) by \(1/q_0\) thus shifts \(y\) by the generator \({\bf m}/q_0\) on the torus. Its law is uniform on the cyclic subgroup \(\Lambda/\mathbb Z^2\), also when that subgroup is trivial.

Let \(g=\gcd(q_0,m_1,m_2)\). The map \(k\mapsto{\bf m}k/q_0\bmod\mathbb Z^2\) has \(g\) preimages per orbit site among \(0\le k<q_0\). Compute the preimage representative \(0\le k_0<q_0/g\), and set \(U=h+k_0+(q_0/g)\lfloor gE\rfloor\). For example, take \(u_1m_1+u_2m_2+u_3q_0=g\) by Bézout. For a representative \(y\) from (1), the integer \((u_1q_0y_1+u_2q_0y_2)/g\) gives \(k_0\bmod(q_0/g)\); take \(k_0=0\) if \(g=q_0\). Thus \(U\) is uniform in each selected block and hence uniform overall, because blocks are selected proportionally to length. On full blocks, \(y={\bf m}U/q_0\bmod\mathbb Z^2\) and \(|X/N-v|\le PB/N=O(n^{-1/2})\).

For a positive integer radius \(R_0\), call a dual vector \(z\) exact if \(z\cdot{\bf m}=0\) over the integers. Suppose that every \(z\in\Gamma\) with \(\|z\|_\infty\le R_0\) is exact. Then
\[
          \operatorname{dist}_{\mathbb T^2}(y,{\bf m}A)\le 2/R_0.
 \tag{2}
\]
To prove this, write \(b_2=\mu b_1+b_\perp\). Reduction gives \(|\mu|\le1/2\), \(|b_\perp|\ge|b_1|/\sqrt2\), and \(|b_2|\le\sqrt{3/2}|b_\perp|\). The dual vectors are
\[
  c_1=b_1/|b_1|^2-\mu b_\perp/|b_\perp|^2,\qquad
  c_2=b_\perp/|b_\perp|^2 .
\]
If \(b_1\) is nonexact, then \(|b_1|>R_0\). Thus \(|c_1|\le(1+1/\sqrt2)/R_0\) and \(|c_2|\le\sqrt2/R_0\); rounding errors of magnitude at most \(1/2\) give (2). If \(b_1\) is exact, its coefficient in (1) has zero error. Since the two independent vectors cannot both annihilate \({\bf m}\), \(b_2\) is nonexact, \(|b_2|>R_0\), and \(|c_2|\le\sqrt{3/2}/R_0\). This proves (2) even when the continuous orbit is contained in a line with a short exact integer relation. [Two-coordinate pilot rounding](aligned-integer-pilot-dilations-on-a-two-dimensional-torus.md)

## The paid short-relation test

At a dyadic radius \(R_0\), the [two-list certificate](certifying-short-relations-between-two-native-pilot-scales.md) either obtains verified complete factors of \(n\) or proves the hypothesis of (2), in \((1+R_0)\operatorname{poly}(S+\log(2R_0))\) expected work. Here absence of \(\varphi(n)\)-divisibility for all nonzero \(z\cdot{\bf m}\) in the box suffices since \(\varphi(n)\mid q_0\). The exact public multiplier \(JP\) can also be included in the test.

For the sufficient version, take two fresh independent uniform units, and compare on them the powers with exponents \(i m_1\) and \(-j m_2\), for \(|i|,|j|\le R_0\). Sorting the two lists of power tuples detects a collision of unequal integer exponents or certifies that no such collision occurs. Equal exponents are allowed; storing the extrema in each equal-key group suffices to find an unequal pair. A missing collision certifies the assertion since \(\varphi(n)\) is a multiple of all unit orders. On a collision try a bounded complete squaring-ladder factorization using the nonzero exponent difference, verify any returned factors, and restart the test on failure. The lcm of the sampled orders equals the exponent of the entire unit group with probability at least \(1-\sum_{t\ge2}t^{-2}>0\): for each prime dividing that exponent a full-primary-order cyclic direct summand is missed by both projections with probability at most its inverse square. On this event every collision difference annihilates the whole unit group. The same exponent works modulo each divisor of the input, since reduction onto its unit group is surjective. At each odd divisor with two distinct bases, a fresh unit has different local 2-order exponents at two such bases with probability at least \(1/2\), giving a verified split by the gcd ladder. Primes and prime powers can be recognized directly. With \(O(\log(2L))\) attempts per composite node, a complete trial succeeds with constant probability at a true annihilator. This proves the expected test cost without charging an unconditional factorization for an incidental proper gcd. [Complete ladder at a supplied multiple](native-unit-trials-and-finite-pilot-factor-recovery.md#recovering-a-period-and-factoring-the-same-input)

## Simulating the current word and keeping the session

The public endpoint strip for \(v\) of width \(nP/N\) near 1 or 2 costs \(O(n^{-1/2})\) probability. There, factor and use the block and the exact \(U\) defined above for every request. Otherwise the block is full. Conditional on these retained tapes, define the discrete Gaussian word at request \((a,b)\) by a fresh uniform circle anchor and three successive displacements
\[
       a y_1+b y_2+\tau(Z_0+Z_i),\quad 1\le i\le3,\qquad
       \tau=(M/P)\sqrt v ,
\]
using four independent fresh standard normals. Its phase is exactly \(rU/q_0\) modulo one. The physical word at the same \(U\) has a computable known-factor coupling to this Gaussian word of mismatch \(O(n^{-1/5})\), uniformly in every positive \(r\). Indeed the mesh floor alters the drift by at most \(1/(rPB)\), and replacing \(\sqrt X/P\) by \(\tau\) costs \(O(n^{-1/2})\) in the mean circle errors. The native deadline is included in that coupling. Every Gaussian word has probability at least a fixed \(\rho>0\) since \(\tau\in[1/4,\sqrt2/4]\). [Uniform native word comparison](native-unit-trials-and-finite-pilot-factor-recovery.md#uniform-comparison-for-the-native-trial)

To obtain the physical law, open a fresh gate of probability \(\gamma=2^{-\lfloor L/16\rfloor}\) at each uncached request. On opening factor, decode \(U\), and sample the conditional residual \(\nu+(\pi-\nu)/\gamma\), where \(\nu,\pi\) are the discrete Gaussian and physical word laws at the retained values. For all large \(n\), the mismatch is below \(\rho\gamma/16\). The two oriented mismatch coins supply this residual with \(O(1/\gamma)\) expected known-factor coupled trials. A finite initial range can be treated directly. On closure the required word has law \(\nu\), obtained by the following search. [Exact word correction](persistent-pilot-records-on-one-pair-count-grid.md#correcting-and-retaining-the-physical-pilot)

Hold the four normals and fresh anchor for the entire current search. Form the four proposed positions using the continuous phase \(rA\) in each displacement. Use successive dyadic radii \(R_0=1,2,4,\ldots\) up to the least such radius at least \(n^{1/8}\). Run the short-relation test. On a certificate, (2) places the true Gaussian position at the \(i\)-th step within \(2iw/R_0\) of the proposed position on the circle, where \(w=|a|+|b|\). Compute all proposed positions to absolute circle error at most \(1/R_0\). If each enclosure is farther than \(6w/R_0\) from the two half-circle boundaries, the proposed bits are the exact discrete Gaussian bits for these tapes. Otherwise continue to the next radius. If the last radius remains ambiguous, factor directly. Whenever either the test or this fallback gives factors, decode the same \(U\), and finish the **current Gaussian word** on its held normals and anchor using \(a y_1+b y_2\). Cache the factors and \(U\) for subsequent direct physical requests. This rule gives exactly \(\nu\) on gate closure even when the factor discovery depends on the proposed word. At the beginning of a request with cached factors simply use the direct physical law. In either cache state the next visible law, before drawing the request's fresh tapes, is the physical law at that same \(U\). Induction proves joint exactness under adaptive choices and stopping.

Conditional on the retained values and the past, each proposed position is uniform modulo one because of its fresh anchor, also after conditioning on the fresh displacements. Reaching a dyadic radius after the first requires ambiguity at the preceding half-sized radius. Hence its unconditional reach probability given that past is at most \(O(\min(1,w/R_0))\). The test's expected work is uniform in the input at that radius. All \(O(L)\) radii together therefore cost \((1+w)\operatorname{poly}(S+\log(2+w))\) per requested word. The direct fallback has reach at most \(O(\min(1,w n^{-1/8}))\); an ordinary verified \(F(n)=n^{o(1)}\) expected factorization is paid there as well as at the endpoint and physical-correction gates. On the fallback and early test discoveries the comparison using the held tapes may require fine precision. Charge the potential cost of that comparison at every request: conditional on any fixed true displacements and the past, each true position is uniform by the independent anchor, so the extra bit precision has a geometric tail. Proposed positions at all radii use only \(O(L+\log(2r))\) initial coordinate bits plus ordinary normal-size guards. [Verified factorization bound](sampling-product-congruences-by-prime-size.md)

Finally the one-time decoding after a data-dependent discovery need not assume uniform tapes conditional on that discovery. The dual lattice has determinant \(q_0/g\). A starting integer basis is \((q_0/g_1,0),(c,g_1/g)\), where \(g_1=(q_0,m_1)\) and \(c\) solves \((m_1/g_1)c=-m_2/g\bmod(q_0/g_1)\), taking zero at modulus one. Integer LLL, basis inversion and the two Bézout computations have polynomial bit cost in \(S\). For each \(i\), \(b_i\cdot{\bf m}\) is either exactly zero, giving a known rounding coefficient, or a nonzero written integer with polynomial bit length. In the latter case \((b_i\cdot{\bf m})A\bmod1\) is unconditionally uniform, so roundoff at a half-integer has a geometric precision tail after the coefficient-length guard. The block cut for \(v\) and the index floor for \(E\) also have only \(O(JN+q_0)\) boundary sites in their unit intervals for the possible block lengths. All potential decoding work may be charged once unconditionally, irrespective of which query caused discovery. No approximation made at an earlier refinement fixes the final pilot. Summing the remaining per-request costs through the stopping time proves the theorem.
