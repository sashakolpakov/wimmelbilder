# Complete inverse-class packets and cusp-cylinder contrasts

This memo applies the classical weight-two Eisenstein transformation to complete congruence classes of the actual inverse table. It gives a joint operation on many stationary cylinders: certain contrasts can be returned as zero with a certified absolute error. The shared packet level remains an explicit divisor-sum reading. No complete native coefficient, useful-menu selection, or all-input factorization algorithm is acquired. No arithmetic target runs are used.

Write \(e_d(v)=\exp(2\pi iv/d)\), \(A(\tau)=\sum_{n\ge1}\sigma(n)\exp(2\pi in\tau)\), and
\[
 M=H^2=3^{2h},\quad h\ge1,\quad 3\nmid N,\quad N>0,
 \qquad K=3^k,\quad 1\le k\le h,\quad D=M/K.
\]
The restriction \(K\ge3\) matters: a unit class modulo \(K\) contains only units modulo \(M\). For \(K=1\), the unrestricted progression also contains nonunits, and the single-progression calculation below would need an extra subtraction. Let \(z\) be a complex number with positive real part. All heat series used here converge absolutely. The actual modular identity and conductor scope are recorded in [the single heat-coefficient source](../a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md) and [the even-conductor companion](even-modulus-conductors-and-factored-neighbors.md).

## Exact packet identity

For a supplied unit \(a_0\bmod K\), define
\[
 \mathcal P_{a_0}(z)=
 \sum_{\substack{y\bmod M\\y\equiv-a_0^{-1}\ (K)}}
 e_M(Ny^{-1}) A\!\left({y\over M}+{iz\over2\pi}\right).
 \tag{1}
\]
All inverses in a phase are taken modulo its full modulus. For \(r\bmod H\), put
\(T_{H,r}(w)=\sum_{B\ge1,\ B\equiv r\ (H)}\sigma(B)e^{-wB}\).
Writing \(y=y_0+Hj\) in (1), the last \(H\) digits give exact character orthogonality. Thus
\[
 \mathcal P_{a_0}(z)=H
 \sum_{\substack{y_0\bmod H\\y_0\equiv-a_0^{-1}\ (K)}}
 e_M(Ny_0^{-1})
 T_{H,Ny_0^{-2}}\!\left(z-{2\pi i y_0\over M}\right).
 \tag{2}
\]
The residue in the subscript is modulo \(H\); \(y_0^{-1}\) in the phase is modulo \(M\). The stationary condition makes the result independent of the chosen lift of \(y_0\). Equation (2) is a packet of exactly \(H/K\) cylinders, including the stationary multiplicity \(H\); it does not assert that its displayed summands have been enumerated.

Set \(z'=4\pi^2/(M^2z)\), which also has positive real part. The reduced-cusp transformation, with the positive Fourier convention above, is
\[
 A\!\left({y\over M}+{iz\over2\pi}\right)
 =E_M(z)-{4\pi^2\over M^2z^2}
 A\!\left(-{y^{-1}\over M}+{iz'\over2\pi}\right),
 \qquad E_M(z)={1\over24}+{\zeta(2)\over M^2z^2}-{1\over2z}.
 \tag{3}
\]
For real positive \(z\) this is the usual Eisenstein formula; holomorphic continuation gives it on \(\operatorname{Re}z>0\). In (1), substitute \(a=-y^{-1}\bmod M\). The summation becomes the full progression \(a\equiv a_0\pmod K\). Its elementary character sum vanishes because \(D\nmid N\). For a positive mode \(n\),
\[
 \sum_{a\equiv a_0\ (K)}e_M((n-N)a)
 =D\,e_M((n-N)a_0)\,\mathbf1_{D\mid n-N}.
\]
Consequently the exact joint identity is
\[
 \boxed{\displaystyle
 \mathcal P_{a_0}(z)=
 -{4\pi^2\over MKz^2}
 \sum_{\substack{j\in\mathbb Z\\N+jD>0}}
 \sigma(N+jD)e^{-z'(N+jD)}e_K(ja_0).}
 \tag{4}
\]
This keeps the minus sign, the inversion sign in the class, and the factor \(D\) from orthogonality. Neither a complete Ramanujan row nor a clipped interval has been substituted for the actual class in (1).

## A paid contrast of large packets

Assume \(0<N<D\), so the indices in (4) have \(j\ge0\). Every packet has the same term
\[
 -{4\pi^2\over MKz^2}\,\sigma(N)e^{-z'N}.
 \tag{5}
\]
Take a written list of unit classes and rational complex weights \(w_a\) with exact \(\sum_a w_a=0\), and a known upper bound \(W_1\ge\sum_a|w_a|\). Put \(\theta=\operatorname{Re}z'\) and \(R=e^{-\theta D}\). Since \(\sigma(n)\le n^2\) and \(N+jD\le2jD\) for \(j\ge1\), (4) gives
\[
 \left|\sum_a w_a\mathcal P_a(z)\right|
 \le {16\pi^2W_1D^2\over MK|z|^2}
 e^{-\theta N}\,{R(1+R)\over(1-R)^3}.
 \tag{6}
\]
This is an explicit absolute bound, not a uniform arbitrary-precision evaluator. Whenever a certified upper bound in (6) is at most the requested tolerance, returning zero evaluates the represented complete packet contrast without individual cylinder values. The list length and coefficient heights are charged. No relative-error assertion is made for a small signed sum.

In the native even-modulus application, take
\[
 q=2M,\quad m=\lceil\log_2q\rceil\ge12,\quad
 0<N\le {M\over32m},\quad |s|\le128m,\quad 8m\le V\le16m,
 \qquad z={2\pi iq\over M^2(s+iV)}.
\]
Here \(s,V\) can be supplied rationals, or \(V=2\pi m/\log2\). Direct calculation gives
\[
 z'={2\pi(V-is)\over q},\qquad
 R=e^{-\pi V/K},\qquad
 {16\pi^2D^2\over MK|z|^2}
 ={M^3(s^2+V^2)\over K^3}.
 \tag{7}
\]
For \(K=3\), use the two unit classes with opposite weights and \(W_1\le2^m\). There are \(2H/3\) cylinders in their union. The bounds \(s^2+V^2\le16640m^2\), \(M\le2^m\), and \(R\le e^{-8m}\) imply
\[
 \left|\sum_a w_a\mathcal P_a(z)\right|
 \le {33280m^2\over27}\,2^{4m}e^{-8m}
 \le 2^{-5m}.
 \tag{8}
\]
For the last inequality, \(33280m^2/27<2^{11}m^2\le2^{2m}\) for \(m\ge12\), and \(e^{-8m}\le2^{-11m}\). Also \(R(1+R)/(1-R)^3\le2R\) in this range. Thus returning zero is a polynomial-bit absolute evaluator for each requested \(0\le b\le5m\), independently of the numerical packet size. Its work comprises reading the written data and checking the exact opposite-weight and size guards. The written length of rational \(s,V\) and the weights is charged; the native transcendental value of \(V\) uses its displayed descriptor and the proved bounds, not an unpriced numerical evaluation.

For \(K=9\) (when \(h\ge2\)) and \(W_1\le1\), (6)--(7) give a bound at most \(Mm^2/64\). After division by \(Mm^2\), use \(33280/9^3<2^6\), \(M^2\le2^{2m}\), and \(e^{-8\pi m/9}\le2^{-3m}\), obtaining \(2^{6-m}\le1/64\). The at most six unit-class weights are written explicitly. This is below the native raw tolerance of order \(qm^2\). Larger \(K\), larger coefficient norms, or higher requested precision must satisfy (6), rather than inherit either special bound. Unknown neighboring divisor sums cannot be silently inserted into (4) to claim arbitrary \(b\)-bit output.

These are pointwise statements on the retained real interval \(|s|\le128m\). No entire Gaussian-integral extension is asserted without an additional outside-core tail and the corresponding signed integration-weight norm invoice.

## Why the common level is not calibrated

Formula (5) still contains \(\sigma(N)\). The complete unweighted sum over unit classes uses \(\sum_{a\bmod K}^{*}e_K(ja)=c_K(j)\); its nonzero common term survives. Computing the contrasts does not compute this level.

The elementary term (3) is identically zero after each class projection, rather than an independent measurement of (5). At the same time, \(\mathrm{Kl}_M(N,B)=0\) for every \(3\mid B\): the first stationary digit would require \(B\equiv Ny^{-2}\pmod3\). Those cross-valuation modes therefore do not supply a calibration either.

Nor does passing to nonunit addresses in the physical odd table give a known scalar. For its original heat parameter \(t>0\), the addresses divisible by three give exactly
\[
 \sum_{\substack{a\bmod2M\\a\ {\rm odd},\ 3\mid a}}
 e_{2M}(-Na)A\!\left({a\over2M}+{it\over2\pi}\right)
 ={M\over3}\!\!\sum_{\substack{j\in\mathbb Z\\N+jM/3>0}}
 (-1)^j\sigma(N+jM/3)e^{-t(N+jM/3)}.
 \tag{9}
\]
This follows by writing \(a=3b\) and applying odd-grid orthogonality at modulus \(2M/3\). While \(N<M/3\), the same unknown divisor sum is its leading term. Further conductor descent eventually permits negative aliases and other divisor sums. The finitely small conductors and their polar backgrounds are computable, but no equation above expresses the shared high-conductor level using only those paid values. An additional joint arithmetic evaluation or a separately acquired calibration remains necessary; this is a statement about the displayed operations, not a lower bound on other algorithms.

## A complete Gaussian-row contrast at K=3

There is a separately paid whole-row extension of (8), with the same fixed precision range. Retain the native hypotheses above and put \(G(s)=\exp[-s^2/(128m)]\). For the two opposite weights \(w_1,w_2\), with \(W_1\le2^m\), define the actual class-weighted Gaussian cusp sum
\[
 \mathcal Z_w=
 \sum_{a_0=1}^{2}w_{a_0}
 \sum_{\substack{\ell\bmod M\\\ell\equiv a_0\ (3)}}
 \sum_{a\in1+2\mathbb Z}
 e_q(-Na)G(a-2\ell)
 A\!\left({a+iV\over q}\right),\qquad q=2M.
 \tag{10}
\]
Changing a cusp representative by \(M\) changes the odd address by \(q\), so (10) is well-defined. This is a smooth, fully periodic Gaussian sum, not a hard ownership mask. Each cusp class is a unit class.

Write \(s=a-2\ell\), which is odd. The cusp transformation at \(\ell/M\) has transformed argument \(-\ell^{-1}/M-q/[M^2(s+iV)]\) and remainder coefficient \(4/(s+iV)^2\). Substituting \(y=-\ell^{-1}\) gives exactly the convention in (1), not its conjugate. The elementary term vanishes for each class because \(\sum_{\ell\equiv a_0(3)}e_M(-N\ell)=0\). Hence
\[
 \mathcal Z_w=4\sum_{s\in1+2\mathbb Z}
 {G(s)e_q(-Ns)\over(s+iV)^2}
 \mathcal P_w\!\left({2\pi iq\over M^2(s+iV)}\right),
 \qquad \mathcal P_w=\sum_{a_0=1}^{2}w_{a_0}\mathcal P_{a_0}.
 \tag{11}
\]
The sign is positive in (11); the negative sign in (4) belongs to the further inversion of the packet. The estimates below also justify absolute convergence and the displayed rearrangements.

On \(|s|\le128m\), (8) applies. Since
\(\sum_{s\in\mathbb Z}G(s)\le1+\sqrt{128\pi m}\le24\sqrt m\),
\[
 4\sum_{s\in1+2\mathbb Z}{G(s)\over s^2+V^2}
 \le {3\over2m^{3/2}}\le {1\over8}\qquad(m\ge12).
\]
The complete core contribution is therefore at most \(2^{-5m}/8\).

For the outside range put \(u=\operatorname{Re}z=4\pi V/[M(s^2+V^2)]\), so \(0<u<1\). The elementary comparison with \(\int_0^\infty(x+1)^2e^{-ux}\,dx\) gives \(\sum_{B\ge1}B^2e^{-uB}\le8/u^3\). Using the complete inverse table (1), rather than a truncated dual series, gives \(|\mathcal P_w(z)|\le8W_1M/u^3\). Thus the absolute summand in (11) is at most
\[
 {2^{5m}\over2\pi^3V^3}
 G(s)(s^2+V^2)^2.
 \tag{12}
\]
For \(|s|>128m\), split the Gaussian in half to gain \(e^{-64m}\). Elementary integral comparisons give
\(\sum_s e^{-s^2/(256m)}\le33\sqrt m\) and
\(\sum_s s^4e^{-s^2/(256m)}\le2^{24}m^{5/2}\).
Together with \((s^2+V^2)^2\le2s^4+2V^4\) and \(V\le16m\), these imply
\[
 {1\over2\pi^3V^3}
 \sum_{s\in\mathbb Z}e^{-s^2/(256m)}(s^2+V^2)^2
 \le2^{40}m^3.
\]
The outside contribution is at most \(2^{5m+40}m^3e^{-64m}<2^{-5m}/2\) for \(m\ge12\). For example, \(m^3\le2^{3m}\) and \(e^{-64m}\le2^{-64m}\) give the still smaller bound \(2^{40-56m}\).

It follows that \(|\mathcal Z_w|<2^{-5m}\). Returning zero is therefore a certified absolute-\(2^{-b}\) evaluator of the entire (10) for \(0\le b\le5m\), in polynomial bit work in the written parameters and weights. No cusp, cylinder, odd-address, mode, or quadrature inventory is executed. This uses the exact opposite-weight condition and the stated norm bound; it does not evaluate the shared unweighted row. The K=9 result above remains pointwise only, and no arbitrary-b extension is inferred.

## The hierarchy still needs its child contrasts

Writing the level in the notation, the exact partition identity is
\[
 \mathcal P^{(K)}_a(z)
   =\sum_{v=0}^{2}\mathcal P^{(3K)}_{a+vK}(z)
 \qquad(3K\le H).
 \tag{13}
\]
At \(K=H\), each packet is a single cylinder with the factor \(H\) in (2). Knowing a supplied singleton does not acquire its ancestors: the other children or their differences must also be priced. The fixed-small-K contrast bounds above do not supply all these differences. Their damping parameter is \(R=e^{-\pi V/K}\), which weakens as \(K\) grows. Once \(K>M/N\), (4) also has negative \(j\) with positive \(N+jM/K\). They cannot be discarded as a positive-index tail.

For comparison, direct truncation of the primal progression at native parameters, to absolute error \(2^{-b}\), retains
\[
 O\!\left(1+{K(b+m)\over m}\right)
 \tag{14}
\]
indices, **conditional on acquiring their individual divisor values**. The negative range has length less than \(NK/M\le K/(32m)\). For the positive tail use \(\sigma(n)\le n^2\), \(\operatorname{Re}z'\ge8\pi m/M\), and the prefactor bound \(4\pi^2/(MK|z|^2)\le4160Mm^2/K\). A cutoff \(j\ge C(1+K(b+m)/m)\), with an absolute sufficiently large \(C\), makes the exponential dominate that prefactor, the quadratic weight and the geometric-tail denominator. All arguments and coefficient-precision guards have polynomial written length. For \(b=O(m)\), the direct count is \(O(K)\), and every retained \(\sigma(N+jM/K)\) remains an unacquired arithmetic value unless a separate source is provided. This is an invoice for direct primal truncation, not a lower bound on another joint algorithm, nor a substitute for the missing child contrasts or common scalar.
