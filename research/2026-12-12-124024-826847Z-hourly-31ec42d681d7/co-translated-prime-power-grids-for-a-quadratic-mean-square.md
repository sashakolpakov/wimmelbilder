# Co-translated prime-power grids for a quadratic mean square

Alexander Kolpakov — Thanksgiving 2026

Let \(e(x)=\exp(2\pi i x)\). For finite integer intervals \(I,K\), define
\[
 H(\alpha)=\sum_{i\in I,\ k\in K}(-1)^{i-k}e\!\left(\alpha(i^2-k^2)\right),\qquad
 H_P(\alpha)=\frac1P\sum_{r=0}^{P-1}H(\alpha+r/P).
\]
Taking \(I=K=[-j,j]\) gives the squared modulus of the alternating quadratic sum. When \(P=p^a\) is a supplied odd prime power, the *entire translated grid* \(H_P(\alpha)\) at any binary-written rational \(\alpha\) can be computed to \(b\) absolute bits in polynomial bit work in \(a,b\) and the binary input lengths. At \(\alpha=1/(2P)\) it is an integer computable by \(O(a+1)\) elementary interval counts. These results also apply with different intervals in the two copies of the quadratic sum.

## Computing the grid

Put \(u=i-k,\ v=i+k\). Orthogonality gives
\[
 H_P(\alpha)=
 \sum_{\substack{i\in I,\ k\in K\\P\mid uv}}
 (-1)^u e(\alpha uv).                                                \tag{1}
\]
The condition is a disjoint union of \(p^a\mid u\) and the \(a\) cases \(v_p(u)=d,\ p^{a-d}\mid v\), \(0\le d<a\). Each exact valuation is the difference of the two divisibility conditions \(p^d\mid u\) and \(p^{d+1}\mid u\). This uses at most \(2a+1\) signed lattice sums, even when \(u=0\).

For one such sum write the conditions as \(A\mid i-k,\ B\mid i+k\), where \(A,B\) are powers of \(p\). With \(g=\min(A,B)\), these imply \(g\mid i,k\), since \(p\) is odd. In the divided intervals put \(i=gx,\ k=gy\). The sole remaining congruence is \(y\equiv\sigma x\bmod q\), where \(q=\max(A,B)/g\), and \(\sigma=1\) when \(A\ge B\), \(-1\) otherwise. Substituting \(y=\sigma x+qz\) leaves a bounded rational polygon with a quadratic phase; the sign adds the linear phase \((i-k)/2\). The finite rational-polygon quadratic sum theorem applies with precision \(b+O(\log(a+2))\) per term. All coefficients and vertices have polynomial binary length. [Rational-polygon quadratic phase theorem](https://github.com/sashakolpakov/wimmelbilder/blob/18edd130159f38db9209ae49aec9c2c5f68d192f/research/2026-12-09/semiprime-recovery-2026-12-01/quadratic-phases-at-the-integer-energy-scale.md)

At the particular shift \(1/(2P)\), equation (1) gives the **unsigned** number of eligible pairs. Indeed \(P\) is odd and \(uv/P\equiv uv\equiv u\bmod2\). For an elementary algorithm, reflect the divided \(y\)-interval when \(\sigma=-1\), reducing to equal residues modulo \(q\). An interval of length \(qh+r\), \(0\le r<q\), gives multiplicity \(h\) to every residue and one more on a cyclic interval of length \(r\). For two intervals the number of equal-residue pairs is \(qh_1h_2+h_1r_2+h_2r_1\) plus the intersection size of the two cyclic remainders. This works for negative endpoints, empty intervals and \(q=1\). Substitution in the signed dissection computes the exact integer independently of the polygon theorem.

## Isolating the first alias

For odd nonsquare \(m\), take a supplied \(P=p^a\mid m\), and an integer \(j\) with \(0\le\Delta=j^2-m<m/2\). Set
\[
 I=[\lceil\sqrt m\rceil,j],\qquad K=[1,\lfloor\sqrt\Delta\rfloor].
\]
All the frequencies \(s=i^2-k^2\) are positive and lie in \([m-\Delta,m+\Delta]\). Define \(c_s\) to be the number of pairs giving \(s\). The coefficient of \(e(\alpha s)\) is \((-1)^s c_s\). In particular \(c_m\) is the number of unordered positive pairs \(d<f,\ df=m,\ d+f\le2j\), by \((d,f)=(i-k,i+k)\). The full alternating quadratic mean over the \(m\)-grid is \(1+4j-8c_m\). [Factor-pair mean-square identity](https://github.com/sashakolpakov/wimmelbilder/blob/e5940509cca0dba182193a67aacf1dca33bcac05/research/2026-12-12-122704-435788Z-hourly-451631bbb1bf/factor-recovery-from-exponentially-thin-quadratic-mean-square-windows.md)

Let \(L=\lfloor\Delta/P\rfloor+1\). The deterministic identity
\[
 \frac1L\sum_{b=0}^{L-1}e(-mb/(PL))\,H_P(b/(PL))=-c_m             \tag{2}
\]
follows because each remaining integer frequency \((s-m)/P\) has absolute value less than \(L\). The grid evaluation above and rounding give the complete first-alias coefficient in \(O((1+\Delta/P)\operatorname{polylog}(2m))\) bit work. Constant absolute error below \(1/2\) for the final mean suffices, and \(O(\log m)\) guard bits cover the known unit phases times the rectangle size. If \(P>\Delta\), the elementary unsigned count already equals \(c_m\).

There is also a continuous and a discrete unbiased estimator. For uniform continuous \(\alpha\bmod1\) use \(X=e(-m\alpha)H_P(\alpha)\). For a finite exact sampling prescription take \(\alpha=t/m\) with \(t\) uniform modulo \(m/P\), where the centering phase equals one. The latter partitions all \(m\) original temporal multipliers into packets of \(P\). In both cases Parseval gives
\[
 \mathbb E X=-c_m,\qquad
 \mathbb E|X+c_m|^2=\sum_{\substack{P\mid s\\s\ne m}}c_s^2.       \tag{3}
\]
For the discrete calculation the frequency interval has width \(2\Delta<m\), so two different surviving frequencies have different residues modulo \(m\). For the real part, the variance is at least half the right side. The coefficients at \(m-rP\) and \(m+rP\) have the same sign; grouping them into each real cosine contributes half the square of their summed magnitudes. Missing coefficients are taken to be zero. Each \(c_s\) is at most the divisor count \(\tau(s)\), since \(u=i-k>0\) determines \(v=s/u\). Thus (3) is \(O((1+\Delta/P)m^{o(1)})\). Here \(\tau(s)=s^{o(1)}\) follows by bounding \(e+1\le p^{\epsilon e}\) at all sufficiently large primes for each fixed \(\epsilon>0\), and absorbing the finitely many small-prime constants.

## What remains after subtracting the auxiliary pairs

In the two-modulus padding, \(m=n^2\kappa,\ \kappa=3^S M,\ P=3^S\asymp n\) with \(n\) coprime to \(\kappa\). At the stated upper endpoint \(j=\lfloor\sqrt{m(1+4^{1-k})}\rfloor\), where \(k=\Theta(\sqrt{\log n})\), the auxiliary factor pairs at the target are exactly those for which \(n\) divides both \(i\) and the second coordinate. This follows because \(n\) is odd, \(d=i-k', f=i+k'\) and the pairs with \(n\mid d,f\) are precisely the scaled auxiliary pairs. Here \(k'\) denotes the second coordinate, to distinguish it from the padding parameter. Remove **every** such coordinate pair from the rectangle before sampling. This subtracts the auxiliary contribution using the same temporal shift. Its value is available by one additional grid computation on the divided intervals with phase \(n^2\alpha\), since multiplication by \(n^2\) permutes the \(P\) shifts and \(n\) is odd. At other frequencies this specifies the full divided rectangle, including its exact integer endpoints.

Write \(c'_s\) for the counts after removal. Equations (2) and (3) still hold with these counts, and the mean now sees only factor-bearing target pairs. The elementary procedure gives \(\sum_{P\mid s}c'_s\) exactly. In particular, it permits an input-dependent numerical lower bound for the remaining variance. Let \(N_I=|I|\), \(N_K=|K|\). Every \(k'\in K\) with \(n\nmid k'\) admits at least \(\lfloor N_I/P\rfloor\) choices of \(i\equiv k'\bmod P\). These pairs all survive. Because the counts are nonnegative integers, (3) yields
\[
 \operatorname{Var}_{\mathbb C}(X)
 \ \ge\ \sum_{P\mid s}c'_s-c'_m
 \ \ge\ (N_K-\lfloor N_K/n\rfloor)\lfloor N_I/P\rfloor-\tau(m). \tag{4}
\]
The same lower bound divided by two holds for the real estimator.

At the upper endpoint, \(N_I\asymp\sqrt m\,4^{-k}\), \(N_K\asymp\sqrt m\,2^{-k}\); the floor errors are negligible as \(n\) grows. Also \(N_I/P\to\infty\), since \(m=n^2PM\) and \(P\asymp n\). Hence (4) is at least a constant times \((m/P)8^{-k}-\tau(m)\), which is \(n^{2-o(1)}\) or larger. This holds on residual blocks reaching the padding construction. For averages of independent copies, variance divides by their number. The bound concerns these co-translated estimators, including their termwise auxiliary subtraction. The deterministic alternative (2) and other algorithms have their own cost analyses.

## Using the full 3-part of the single-modulus construction

The ranked prime pad has \(m=n\kappa,\ \kappa=P\prod_{i=1}^k P_i\), where \(P=3^S B^k,\ B=3^{8k+10},\ 3^S\asymp n\), and \(1\le\prod_i(P_i/B)<4\). Hence \(P\asymp\sqrt m\) is the full public 3-part of \(m\), even though its bit length is comparable to that of the hidden input \(n\). At the true alias precisely the nonsplitting pairs have \(n\mid i-k'\) or \(n\mid i+k'\). One can remove both congruences throughout the co-translated rectangle. In each divisibility term \(A\mid i-k', B'\mid i+k'\), inclusion-exclusion multiplies either modulus, or both, by \(n\), since \((n,P)=1\). For the resulting odd \(A,B'\), divide \(i,k'\) by \(g_0=\gcd(A,B')\) and use CRT on the coprime quotients. This gives one congruence \(y\equiv c x\bmod q\), so the polygon evaluator applies again. The unsigned count is elementary as well. For \(x\) in the divided interval and \(l\le y\le h\), sum \(\lfloor(h-cx)/q\rfloor-\lfloor(l-1-cx)/q\rfloor\) by the Euclidean floor-sum algorithm. Thus the more selective subtraction costs polynomial bit work at each grid shift. [One-modulus ranked pad](https://github.com/sashakolpakov/wimmelbilder/blob/08ddbac9cb4b6eca59621244aef9c1b72ac9c78c/research/2026-12-12-123858-715746Z-hourly-4d467b5b3bf9/ranked-divisors-of-a-prime-pad-for-one-modulus-factor-recovery.md)

To lower-bound the residual, write \(P=3^a\) and use only \(g\mid i,k'\) for \(g=3^{\lceil a/2\rceil}\). Then \(P\mid i^2-k'^2\) and \(P\le g^2\le3P\). In the divided intervals there are \(X\ge N_I/g-1\) first coordinates and \(Y\ge N_K/g-1\) second coordinates. For each second coordinate at most \(2\lceil X/n\rceil\) first coordinates are excluded: \(g\) is a unit modulo \(n\). At the upper endpoint \(X,Y\to\infty\), since \(g\asymp m^{1/4}\) and \(k=\Theta(\sqrt{\log n})\). The surviving count is therefore at least \(Y(X-2\lceil X/n\rceil)\gg N_I N_K/P\). Subtracting at most \(\tau(m)\) center points gives complex variance \(\gg (m/P)8^{-k}-O(\tau(m))\), at least \(n^{1-o(1)}\) since \(m/P=n\prod_iP_i\ge n\). The real part retains at least half. This estimate uses the whole public prime-power grid and removes the unhelpful congruences before taking the variance.

## Reproducible checks

The accompanying standard-library program tests the elementary count exactly on 225 rectangles. It compares 48 literal complex sums of translated quadratic products with their projected sums, with maximum absolute discrepancy \(8.49\cdot10^{-15}\) in double precision. Across 54 finite variance tests, including 20 with the common auxiliary term removed, the 30,540 temporal sites give maximum discrepancy \(7.11\cdot10^{-15}\) for the tested moment identities and inequality. On four fixed large pads, the elementary routine counts the entire surviving rectangle for grids of 202, 401, 801 and 1,600 bits in cardinality. The certified integer lower bounds in (4) have respectively 438, 876, 1,761 and 3,530 bits. These large calculations use known fixture factors only for the diagnostic upper bound \(\tau(m)\).

A separate finite check evaluates the full centered quadrature (2) directly in 54 cases, with maximum absolute discrepancy \(1.05\cdot10^{-15}\) in double precision. It checks the two excluded congruences exactly on 350 small rectangles. On three ranked prime pads with \(1,923\)-, \(3,124\)- and \(6,364\)-bit temporal grids, the explicit lower bounds have \(1,912\), \(3,112\) and \(6,346\) bits. The supplement uses FLINT primality tests to certify its auxiliary primes.
