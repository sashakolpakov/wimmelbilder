# Complete confluent packets of Cauchy powers

This finite lemma extends the [distinct-pole determinant bound](../a-quantitative-bound-for-cauchy-power-determinants.md) to supplied complete derivative packets. It gives a quantitative cancellation bound uniform in a common large exponent. The final factor-candidate corollary is conditional on visibility of a supplied bank; it does not discover useful poles or prove an all-input factoring bound.

## The determinant and permanent

Let real rates and distinct real poles satisfy
\[
 r_1<\cdots<r_k,\qquad t_1>\cdots>t_q,\qquad r_1>t_1.
\]
At pole \(t_a\) include the complete packet \(j=0,\ldots,m_a-1\), with \(m_a\ge1\) and \(\sum_a m_a=k\). Order packets by decreasing pole and their columns by increasing \(j\). For real \(P\ge1\), set
\[
 F_{i,(a,j)}=(r_i-t_a)^{-P-j},\qquad
 s=\sum_a\binom{m_a}{2},\qquad c_j(P)=\frac{(P)_j}{j!}.
\]
Then \((-1)^s\det F>0\). Suppose additionally that all rates and poles are rational, with absolute numerators and positive denominators at most \(2^H\), where \(H\ge1\). Writing \(\operatorname{perm}F\) for the positive permanent,
\[
 \frac{|\det F|}{\operatorname{perm}F}
 \ge
 \frac{2^{-(6H+2)\binom{k}{2}}}
 {(k!)^2\prod_{a=1}^q\prod_{j=0}^{m_a-1}c_j(P)}
 \ge
 \underbrace{\frac{2^{-(6H+2)\binom{k}{2}}}
 {(k!)^2(P+k)^s}}_{\gamma}.                                  \tag{1}
\]
Positive row and column scalings leave this ratio unchanged. For \(k=1\) the ratio is exactly one; for \(P=1\) every \(c_j(P)=1\). The complete-packet condition is essential to this proof. No corresponding relative lower bound is asserted here for a minor obtained by deleting arbitrary derivative orders.

To prove the assertion, write \(a(i)\) for the packet occupying diagonal position \(i\), and put
\[
 D_0=\prod_i(r_i-t_{a(i)})^{-P},\quad
 R=\prod_{i<\ell}(r_\ell-r_i),\quad
 T=\prod_{a<b}(t_a-t_b)^{m_am_b},\quad
 \Delta=\min_{i,a}(r_i-t_a)>0.
\]
Replace packet \(a\) by the distinct poles \(t_a,t_a-\epsilon,\ldots,t_a-(m_a-1)\epsilon\), with \(\epsilon>0\) small enough to preserve the order of packets. Apply the distinct-pole theorem and divide both sides by all positive within-packet pole differences. Taylor expansion of the columns, or successive divided differences, gives the limit
\[
 (-1)^s\det[\partial_t^j(r_i-t_a)^{-P}/j!]_{i,(a,j)}
 =(-1)^s\det F\prod_{a,j}c_j(P).
\]
The sign occurs because the perturbed poles within a packet decrease while the derivative orders increase. The diagonal product tends to \(D_0\), the remaining pole differences tend to \(T\), and the minimum pole tends to \(t_q\). Consequently
\[
 \frac{(-1)^s\det F}{D_0}
 \ge \frac{RT}{k!\prod_i(r_i-t_q)^{k-1}\prod_{a,j}c_j(P)}>0.     \tag{2}
\]
This is a symbolic finite limit, not a numerical extrapolation requiring small \(\epsilon\).

For any permutation product in \(F\), separate the common powers \((r_i-t_a)^{-P}\) from the extra factors \((r_i-t_a)^{-j}\). The ordered common-power product is maximal by the positive two-by-two rearrangement inequality, including repeated poles; it equals \(D_0\). The extra inverse-gap powers have total exponent \(s\). Thus
\[
             \operatorname{perm}F\le k!D_0\Delta^{-s}.           \tag{3}
\]
Combining (2) and (3) proves the scale-sensitive bound
\[
 \frac{|\det F|}{\operatorname{perm}F}
 \ge \frac{RT\Delta^s}
 {(k!)^2\prod_i(r_i-t_q)^{k-1}\prod_{a,j}c_j(P)}.               \tag{4}
\]
Let \(C=\binom{k}{2}\). There are \(C\) rate-gap factors, \(C-s\) cross-packet pole-gap factors, and \(s\) factors \(\Delta\) in its numerator. Each is at least \(2^{-2H}\). The denominator contains \(2C\) gap factors, each at most \(2^{H+1}\). This gives \(2^{-(6H+2)C}\). Finally \(c_j(P)\le(P+k)^j\), giving (1). In particular the disappearing within-packet gaps are exactly compensated in the height invoice by the extra inverse-gap powers in (3).

## Binary arithmetic and what the lemma supplies

The analytic statement holds for all real \(P\ge1\). For an algorithm, take \(P\) to be a rational input in binary, or an integer in binary as in the application below. The numerical bank size \(k\) is charged. Each \(c_j(P)\) can be acquired by \(j\) rational multiplication/division steps; for integer \(P\), it is \(\binom{P+j-1}{j}\). Its bit height is polynomial in \(k\) and the input height of \(P\). In particular
\[
 \log_2(1/\gamma)
 =(6H+2)\binom{k}{2}+2\log_2(k!)+s\log_2(P+k)                  \tag{5}
\]
is polynomial in \(k,H,\log(P+1)\) for binary integer \(P\). No work proportional to the numerical exponent is used. Powers and their scales may be kept in exact binary-power or logarithmic form.

Equation (1) controls cancellation in the full determinant expansion relative to its permanent. It does not by itself acquire a Gram matrix, a stable frame, or small relative error for incomplete cofactors. Upper permanent bounds for those cofactors suffice for the following candidate theorem. The already acquired distinct-pole [cardinal-coordinate source](../cardinal-coordinates-for-grams-of-cauchy-product-profiles.md) uses single-profile cutoffs followed by one-dimensional cross sums for arbitrary \(P\ge E\); no claim that every mixed cross-profile gauge is convex is needed here.

## Conditional native factor candidates

Let \(N\ge4\), \(L=\operatorname{bitlen}(N)\), and binary integers \(P\ge E\ge N\). Work on the full ordered proper cap
\[
 \Omega=\{(x,y)\in\mathbb Z^2:2\le x<y<N,\ xy\ge N\}.
\]
Put \(d=y-x\), \(r=((x+y)/d)^2\). Supply distinct rational poles
\(t_a<((N+1)/(N-3))^2\) and complete packets as above, and use the positive profiles
\[
                   f_{a,j}(x,y)=d^{-E}(r-t_a)^{-P-j}.           \tag{6}
\]
Given an integer \(b_\eta\ge0\), suppose some unknown complex linear combination \(g\) of these profiles is nonzero and satisfies
\[
 \frac{\sum_{w\in\Omega:\,xy=N}|g(w)|^2}
      {\sum_{w\in\Omega}|g(w)|^2}\ge2^{-b_\eta}.                \tag{7}
\]
There is a deterministic verified-factor search with bit work polynomial in \(k,L,\log(P+1),\log(E+1),b_\eta\) and the written pole heights. No coefficients of \(g\) are required. This concerns a visible factor with \(x<y\); perfect squares may also be checked directly. The proof uses the paid single-profile angular selection and line enumeration from the [native distinct-pole candidate theorem](../factor-candidates-from-coherent-cauchy-powers-on-the-product-cap.md) and the [cardinal-coordinate construction](../cardinal-coordinates-for-grams-of-cauchy-product-profiles.md), plus [fine signed-power sums on an interval](../fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md).

A rate fixes a ray. On a ray all profiles scale as \(d^{-E}\), so its least legal multiple is a simultaneous maximizer. Call it the representative. If fewer than \(k\) rays exist, the paid angular selections list them all; test \(xy=N\) on each. Otherwise let \(\mu_i\) be the \(k\)-th largest representative value in column \(i\). Let \(V\) be the maximum product obtained by assigning distinct rays to the \(k\) columns, and \(V_{-i}\) the same maximum with column \(i\) omitted. Then
\[
                         V\ge\mu_iV_{-i}.                      \tag{8}
\]
Indeed one of the best \(k\) rays in column \(i\) remains available for any assignment of the other \(k-1\) columns.

Take the representative rows of an assignment attaining \(V\), but only for the proof: the algorithm need not acquire that assignment. Their matrix has permanent at least \(V\). Choose \(H\) to bound all pole heights and all physical rate heights; \(2L+3\) suffices for the latter. Equation (1), with its harmless positive row factors, gives determinant magnitude at least \(\gamma V\). Every cofactor deleting column \(i\) is at most \((k-1)!V_{-i}\) in absolute value, even when an incomplete packet makes that cofactor zero. Cramer's rule therefore gives, for the coefficients \(c_i\) of \(g\),
\[
 |c_i|\mu_i\le C_0\|g\|_\infty,\qquad C_0=k!/\gamma.           \tag{9}
\]
This estimate uses upper bounds on all minors, not relative conditioning of incomplete ones.

There are fewer than \(N^2\) words. By (7) some true word \(w\) satisfies \(|g(w)|\ge2^{-b_\eta/2}\|g\|_\infty/N\). Combining this with (9), some column obeys
\[
              f_i(w)\ge\frac{2^{-b_\eta/2}}{kNC_0}\mu_i.        \tag{10}
\]
For each column select and remove \(k-1\) half-maximum rays, testing each whole ray for a true pair. Such a selection is paid: the squared profile in (6) is a high symmetric jet with order \(J=2(P+j)-E\ge E\). Apply the existing proxy/support selection on every remaining open angular sector; strict rational ray exclusions are handled by the already priced boundary sections and bulk scaling. Every failed sector and selected ray is charged. If \(U_i\) is the remaining maximum, then \(U_i\le2\mu_i\), since the preceding \(k-1\) selected representatives and a remaining maximizer give \(k\) distinct rates of value at least \(U_i/2\).

If the true word from (10) has not already been found, its remaining sector has local maximum at most \(U_i\). Choose an integer
\[
                 T\ge b_\eta+\log_2(kNC_0)+2.                 \tag{11}
\]
Then its profile value is at least \(2^{-T-1}\) times that sector's maximum. Use the existing squared-profile line enumeration on each sector with relative omitted-mass tolerance less than \(2^{-2T-2L-6}\). Since a sector has fewer than \(N^2\) sites, its omitted squared mass is smaller than this true word's squared value. The union of retained integer lines must therefore contain the word. On each retained line solve the resulting quadratic equation \(xy=N\), then verify integrality, properness and all domain guards. This also tests the earlier rays. The number of lines, their bit heights and all accuracies are polynomial in (11) and the input parameters. Numerical enumeration in a source's large-cutoff fallback is polynomial because that branch itself bounds \(N\) by the cutoff. Equation (5) completes the cost bound.

No all-input visibility premise is proved by this construction. It removes a conditioning problem for a supplied full-packet bank; acquiring parameters for which (7) holds remains a separate arithmetic task. In particular this finite corollary is not an \(L[1/4,O(1)]\) factoring algorithm.
