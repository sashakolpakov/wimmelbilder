# Prescribed and random harmonics of two common-quantile sites

Alexander Kolpakov — Thanksgiving 2026

Let \(n\) be composite and coprime to six, let \(p\) be its least prime, and put \(q=n/p\) and \(P=p-1\). At address \(n-1\) on \(n\) and \(3n\), write the integer sites at one common uniform quantile as \(X_1=q+\lfloor(n-q)U\rfloor\) and \(X_3=3q+\lfloor(n-3q)U\rfloor\). For a positive written modulus \(m\), let \(e_m(t)=\exp(2\pi i t/m)\) and
\[
                  H(a,b)=\mathbb E e_m(aX_1+bX_3).
\]
We give three results. At a prescribed transverse direction \(a+b\not\equiv0\pmod m\) with \(m\le\sqrt n\), a deterministic search costing \(O((1+1/\epsilon)\operatorname{poly}(L))\), \(L=\log(2nm)\), returns a verified proper divisor or certifies \(|H|\le\epsilon\). This yields an exact phase coin or a verified divisor in expected polynomial bit work, and a standalone exact phase coin on semiprimes. When \(a+b\) is uniform modulo \(m\), even if \(b\) is chosen after seeing its value, the standalone exact coin has polynomial expected work on general inputs, for every binary \(m\). Finally, standalone evaluation at one prescribed direction on a product with a known prime decides whether that prime is the least. Prescribed numerical evaluation up to inverse-polynomial error and this prime comparison reduce to each other. The prime comparison is distinct from an actual factoring algorithm at the quarter budget.

Here a phase coin has success probability \((1+\Re H)/2\), or \((1+\Im H)/2\) with the same cost. Signed coefficients enter only through their residues, apart from their input lengths. The case \(m=1\) is immediate.

## Separating the two frequencies

Use the earlier exact representation \(U=(J+Z)/q\), \(PZ=k+v\), where \(J,k,v\) are independent uniform choices in \(\{0,\ldots,q-1\},\{0,\ldots,P-1\},[0,1)\), respectively. Then
\[
 X_1=q+PJ+k,\quad X_3=3q+(P-2)J+k+d,\qquad
 d=\left\lfloor((P-2)v-2k)/P\right\rfloor .
\]
For fixed \(v\), the three values \(d=0,-1,-2\) occupy consecutive integer intervals in \(k\), some possibly empty. Write \(D_t(x)=t^{-1}\sum_{j=0}^{t-1}\exp(2\pi ijx)\), and use \(|z|_m\) for least absolute residue. With \(s=a+b\) and \(c=sP-2b\),
\[
 H=e_m((a+3b)q) D_q(c/m) F,\qquad
 F=\mathbb E e_m(sk+bd).
\]
The finite geometric series gives \(|D_q(c/m)|\le\min(1,m/(2q|c|_m))\). Applying the same estimate to the three integer intervals before averaging gives \(|F|\le\min(1,3m/(2P|s|_m))\). A zero denominator omits that bound. [Published common-quantile residue representation, equations (1) and (4)](https://github.com/sashakolpakov/wimmelbilder/blob/ef7d6318720ca8a8f4f94c015180099ab97dd62e/research/2026-12-12-152125-901435Z-hourly-ab2df0cdd051/exact-residues-of-two-divisor-gap-sites-at-a-common-quantile.md)

The diagonal projection has a simpler exact law. Put \(h=P/2\). For \(0\le k<h\) the conditional probability of \(d=0\) is \(1-k/(h-1)\), and the other value is \(-1\). Increasing \(k\) by \(h\) decreases \(d\) by one. Hence the three masses of \(d\) are \(1/4,1/2,1/4\). In particular
\[
          X_3-X_1\ \stackrel{\rm law}=\ 2K-B_1-B_2,
\]
where \(K\) is uniform on \(\{1,\ldots,q\}\) and the two bits are independent and fair, independent also of \(K\). For \(s=0\) the phase thus has modulus \(|D_q(2b/m)|\cos^2(\pi b/m)\). This projection keeps only a single unknown interval length.

## A linear-in-reciprocal-precision search

Suppose \(s\ne0\pmod m\), \(m\le\sqrt n\), and \(0<\epsilon\le1\) is rational. Set \(R=\lfloor\sqrt n\rfloor\), \(g=\gcd(s,m)\), \(S=m/g\), and \(t=|s|_m\). If \(|H|>\epsilon\), the two estimates separately require
\[
 p\le P_{\max}=\min(R,\lfloor1+3m/(2t\epsilon)\rfloor),
 \qquad |c|_m\le m/(2R\epsilon).
\]
Enumerate the integers \(j\) in this last symmetric range with \(j\equiv-2b\pmod g\). After dividing by \(g\), the congruence \(s(v-1)\equiv j+2b\pmod m\) gives one class of possible integers \(v\) modulo \(S\). Check divisibility into \(n\) for its members in \([5,P_{\max}]\). Every hit is a proper factor. If there are no hits, the true least prime cannot support a harmonic larger than \(\epsilon\).

The number of integers checked, including the cost of initiating all progression scans, is
\[
 O\big((1+S/(R\epsilon))(1+P_{\max}/S)\big)=O(1+1/\epsilon).
\]
Indeed \(S\le R\), \(P_{\max}\le R\), and \(g\le t\) gives \(P_{\max}/S\le 1+3/(2\epsilon)\). The congruence restriction on \(j\) pays for nonprimitive public coefficients.

To generate the exact coin, retain one uniform threshold \(V\) on \([0,1]\). At precision \(\epsilon=2^{-j}\), read enough bits to enclose \(V\) within \(\epsilon/4\). A threshold already separated from the interval \([1/2-\epsilon/2,1/2+\epsilon/2]\) needs only the search at that precision. A certificate decides the original comparison, and a factor ends the factor-or-output contract. One may instead determine the first dyadic precision with that separation and perform just its search. Cap the search at a full trial scan through \(R\). Reaching precision \(2^{-j}\) requires \(|V-1/2|=O(2^{-j})\), so its probability pays for \(O(2^j)\) tests through \(j=O(\log n)\). On the final unresolved interval one can factor by the full trial scan. This proves polynomial expected bit work with a proper-divisor exit. The non-exit outcome agrees with the ideal coin on the same tape.

On semiprimes a divisor gives \(p\) by one division and comparison. With \(p\) known, compute \(H\) to any requested absolute precision in polynomial bit work and compare it against the same retained ticket. Specifically the probability of each \(d\) given \(k\) is a piecewise affine function of \(k\) on a constant number of intervals, obtained by clipping the allowed \(v\)-interval to \([0,1)\). Its sums against \(z^k\) reduce to finite geometric sums and their first derivatives, with \(z=1\) handled as an arithmetic sum. For a nontrivial \(m\)-th root the denominator satisfies \(|1-z|\ge4/m\), so ordinary certified trigonometric evaluation with \(O(j+\log(2nm))\) working bits, with a sufficiently large absolute multiplier, encloses the sum to \(j\) absolute bits. The unconditional chance that a retained uniform threshold needs an extra \(j\) bits away from a fixed true comparison point is \(O(2^{-j})\), including when factor discovery depended on its prefix.

## An exposed random direction

For uniform \(s\bmod m\), let a public rule choose any \(b\) conditional on \(s\), independently of the native quantile, and set \(a=s-b\). For \(s\ne0\), search directly for the least prime by trial division through \(1+3m/(2|s|_m\epsilon)\), clipped at \(R\). Either it is found and the same retained comparison can be completed, or the three-interval estimate certifies \(|H|\le\epsilon\). The threshold integration above costs \(O((1+m/|s|_m)\operatorname{poly}(L))\) conditional on \(s\). Its average over nonzero residues is polynomial in \(L\), by the harmonic sum.

If \(s=0\) and \(2b\equiv0\), the diagonal formula gives \(H=1\) for \(b\equiv0\) and \(H=0\) otherwise. For the remaining diagonal directions, \(|H|\le m/(2q)\le m/(2p)\). The same retained comparison with trial bound \(m/(2\epsilon)\) therefore costs \(O((1+m)\operatorname{poly}(L))\), paid by the probability \(1/m\) of the diagonal branch. This proves the standalone random-direction result for all binary \(m\). On prime inputs or inputs divisible by 2 or 3 the two native endpoints are directly known by the small-divisor rules in the published residue proof. One may draw the two whole sites using an integer rank modulo the least common multiple of their lengths, then generate the phase coin from the single resulting value. No expected-time statement here charges for a caller's own choice of \(b\).

## A prime comparison from a prescribed direction

Given the original rough composite \(n\) and a known prime \(5\le r\le n\), form \(N=nr\), take \(m=r\), and prescribe \(s=1,b=h=(r-1)/2\). This lies in the range \(m\le\sqrt N\). If \(p<r\), the new least prime remains \(p\). The new quotient \(N/p\) is a multiple of \(r\) and the \(J\)-frequency \(p-r\) is nonzero modulo \(r\). The full one-dimensional residue is exactly uniform. If \(r\le p\), the least prime of \(N\) is \(r\) and the \(J\)-frequency is zero. In this case the actual integer form is distributed as
\[
          (1-h)X_1+hX_3=N+I-J',
\]
with independent \(I\) uniform on \(\{0,\ldots,h-2\}\) and \(J'\) uniform on \(\{0,\ldots,h-1\}\). In fact \(k+hd\) is unchanged when \(k\) increases by \(h\) and \(d\) decreases by one. On the first half of the \(k\)-range its two conditional values are \(k\) and \(k-h\) with probabilities \(1-k/(h-1)\) and \(k/(h-1)\). Counting the ordered differences \(I-J'\) gives exactly these masses.

The resonant mean is \(D_{h-1}(1/r)\overline{D_h(1/r)}\). Its magnitude is at least \(4/\pi^2\), since both lengths are at most \(r/2\), and its phase is \(-\pi/r\). An approximation to the complex mean with absolute error \(1/8\), or a constant-accuracy expectation for the real coin, distinguishes the two cases. Conversely, a test deciding whether a known prime is the least or tied for least can evaluate a prescribed transverse harmonic to error \(\epsilon\) on all rough composites with \(m\le\sqrt n\): run the progression search, test which prime divisors among its candidates are least, evaluate with the actual least prime if found and return zero otherwise. This costs polynomially many operations and calls in \(L,1/\epsilon\). If the comparison is randomized with constant error, amplify it across the list. The equivalence concerns prime pivots. It supplies neither a procedure for arbitrary integer pivots nor a proved all-input quarter-time factoring algorithm.

Even if the experimental modulus is required to be at most the actual least prime at every query, the local test persists. Given a public lower bound \(p\ge L_0\ge5\) and a prime \(r\in[L_0,3L_0/2]\), use \(m=L_0\). In the resonant case the modulus of the same public Dirichlet product exceeds \(0.09\), since \(h/m\le3/4\). In the other case \(0<r-p<m\), so the amplitude is at most \(m/(2(N/p))\le L_0/(2n)\). The phase in the resonant case is explicitly known from \(N,m\). Taking sufficiently large inputs makes this a fixed separation, and bounded cases may be computed directly.

## Direct finite checks

Two registered controls used reference factors only to generate and grade the exact common-quantile law. Nine native composites gave 1,725 complete phase histograms identical to direct rank integration and all nine integer difference distributions agreed. Among 4,296 transverse candidate lists at three precisions, 3,028 contained the least prime. On the other 1,268, complex ball arithmetic directly certified the requested bound. The prime-pivot suite compared 54 native input and pivot pairs. All 16 resonant integer histograms matched the two-independent-interval formula and all 38 nonresonant residue tables were exactly uniform. These counts include nine ties and six examples with the pivot present as a nonleast prime.
