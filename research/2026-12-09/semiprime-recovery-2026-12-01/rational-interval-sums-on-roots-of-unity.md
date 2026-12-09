# Fine interval sums of rational functions on roots of unity

Let \(M\ge1\) be a binary integer, \(e(t)=\exp(2\pi it)\), and let \(U,D\) be written polynomials with complex dyadic coefficients and degrees at most the numerical parameter \(d\). Suppose \(D\not\equiv0\). Let \(H\ge1\) be an ordinary rational height bound: each real or imaginary coefficient component is written as \(n/2^e\) with \(|n|<2^H\) and \(0\le e\le H\). On a written integer interval \(I=[a,b]\cap\mathbb Z\subseteq[0,M-1]\), supply a rational \(0<\delta\le1\) such that
\[
             |D(e(c/M))|\ge\delta\qquad(c\in I).
 \tag{1}
\]
For accuracy \(p\ge1\), there is a deterministic algorithm computing
\[
             S_I=\sum_{c\in I}\frac{U(e(c/M))}{D(e(c/M))}
 \tag{2}
\]
to absolute error at most \(2^{-p}\), in bit work polynomial in
\[
      d,\ H,\ p,\ \log(2M),\ \operatorname{bits}(\delta).
 \tag{3}
\]
The denominator-gap dependence is through its written length and \(\log(1/\delta)\), not numerical \(1/\delta\). Bound (1) is supplied; this theorem does not separately test it. An empty interval returns zero. The cases \(M=1\), \(d=0\), and \(U\equiv0\) are direct. Laurent inputs are allowed after multiplying numerator and denominator by the same monomial; charge their resulting ordinary degrees. No lower bound is required between queried grid points, or at excluded labels.

The algorithm isolates a polynomial number of individual labels near projected poles and polynomially approximates the ratio on every remaining label interval. It uses exact integer power sums, rather than a complete-grid trace formula. The construction was proposed in the root discussion and developed by the convex supplier reviewer.

## Acquiring projected poles

Assume \(M\ge2,d\ge1\). Approximate all complex roots of \(D\), including repeated roots, to absolute error less than \(1/(2^{20}M)\). To use an integer-coefficient routine, clear denominators in \(D(z)\overline{D(\bar z)}\). Its degree is at most \(2d\), its coefficient lengths are polynomial in \(d,H\), and the additional conjugate roots are harmless. Integer-polynomial isolation and refinement, including multiplicities, has polynomial bit cost in degree, coefficient length and requested precision. [Mehlhorn, Sagraloff and Wang, Theorem 5, printed pp. 19–21](https://arxiv.org/pdf/1301.4870#page=19)

Retain every approximate root whose modulus lies between \(1/3\) and \(3\), using exact comparisons of squared dyadic moduli. Every retained true root has modulus in \([1/4,4]\); every omitted true root has modulus less than \(1/2\) or greater than \(2\). For each retained root compute a rational angle \(\alpha_i\in[0,1)\) with circular error less than \(1/(100M)\) from its true argument divided by \(2\pi\). Argument evaluation on this annulus, with constant extra guard bits, has polynomial cost. An argument-cut ambiguity is handled by circular error.

Store the projections \(M\alpha_i+kM\), \(k=-1,0,1\). Declare a label isolated if its distance from one of them is at most \(16\). Exact floors and ceilings acquire this list without scanning the grid; it contains \(O(d)\) labels. Reserve each isolated label in \(I\) for the direct singleton evaluation below. The grid gap (1), \(\|U\|_1\le(d+1)2^{H+1}\), and guarded evaluation of \(e(c/M)\) give absolute error \(2^{-p}/(16M)\) per label in polynomial precision. Thus a pole almost halfway between adjacent labels does not require determining its exact position relative to either label.

## A short interval partition

Apply binary subdivision to \(I\). A node \([l,u]\cap\mathbb Z\) with at least two sites has \(\ell=u-l\ge1\). Accept it as a panel if it contains no isolated label and
\[
 \ell\le M/4096,\qquad
 4096\ell\le\operatorname{dist}([l,u],\mathcal P),
 \tag{4}
\]
where \(\mathcal P\) is the projection list; distance to the empty list is infinity. Otherwise split into two consecutive integer halves. Every singleton is evaluated directly by (1), whether or not it was designated isolated. Ownership is disjoint.

There are \(O((d+1)\log(2M))\) panels and singletons, with an absolute constant allowed to contain 4096. The length condition can fail only in a constant number of initial levels. At a later level all node lengths differ by at most a constant factor. Failure of the distance condition places a node within a constant multiple of its length from one of \(O(d)\) projections, so only \(O(d+1)\) disjoint nodes at that level fail. Nodes containing isolated labels add another \(O(d+1)\) failures. There are at most \(\lceil\log_2 M\rceil+1\) levels. This also bounds total work and leaves. No inverse separation between distinct pole projections enters this count.

## Complex bounds on one accepted panel

Let \(c_0=(l+u)/2\) and put
\[
 z(t)=e\!\left(\frac{c_0+(\ell/2)t}{M}\right),\qquad
 F(t)=U(z(t))/D(z(t)).
 \tag{5}
\]
Admitted labels correspond to real \(|t|\le1\). On \(|t|\le2\), the radius \(|z(t)|\) lies between \(e^{-2\pi/4096}\) and \(e^{2\pi/4096}\). For a retained pole, (4) and projection uncertainty leave the real label argument at distance at least \(4094\ell\) from every lift of that pole's argument. The three stored translates suffice because the disk's real label coordinates lie in \([-M/4096,M+M/4096]\). For radii \(r,s\) and circular angular distance \(\theta\in[0,1/2]\),
\[
 |r e(\theta)-s|^2=(r-s)^2+4rs\sin^2(\pi\theta).
 \tag{6}
\]
Using \(\sin(\pi\theta)\ge2\theta\) and the annular bounds gives, conservatively,
\[
                  |z(t)-\rho_i|\ge\frac1{10M}.
 \tag{7}
\]
Omitted poles are uniformly separated by their radii and obey the same estimate. With no poles the following bound is just the constant-denominator bound. The nonzero leading dyadic coefficient of \(D\) has modulus at least \(2^{-H}\). Factoring only for this estimate, including multiplicities, gives
\[
 |D(z(t))|\ge2^{-H}(10M)^{-d},\qquad |F(t)|\le2^{B_*},
 \quad B_*=2H+8(d+1)(\lceil\log_2 M\rceil+1)+8.
 \tag{8}
\]
The numerator estimate uses its coefficient norm and the displayed radius bound. These are complex-disk estimates. They do not infer a continuum gap from (1). Poles on the unit circle are permitted between isolated grid labels.

## Taylor coefficients, exact sums and precision

Cauchy's bound gives \(|[t^j]F|\le2^{B_*-j}\). Truncate after degree
\[
             q=p+\lceil\log_2 M\rceil+B_*+10.
 \tag{9}
\]
The discarded series is at most \(2^{B_*-q}\le2^{-p}/(1024M)\) on \([-1,1]\). Acquire every retained coefficient to absolute error
\[
       2^{-p-\lceil\log_2 M\rceil-\lceil\log_2(q+1)\rceil-12}.
 \tag{10}
\]
Their combined value error is at most \(2^{-p}/(4096M)\).

These coefficients are acquired, not supplied jets. Set \(z_0=e(c_0/M)\) and \(\omega=\pi i\ell/M\). For \(P=U,D\),
\[
 [t^j]P(z_0e^{\omega t})
       =\frac1{j!}\sum_{k=0}^{d}P_kz_0^k(k\omega)^j.
 \tag{11}
\]
Compute \(\pi,z_0\) with guarded precision, form the two finite coefficient arrays, and use ordinary truncated series division. The denominator's constant coefficient has the lower bound (8); every input series coefficient has a bound \(2^{O(H+d+\log(q+2))}\). Sequential division through degree \(q\), with an additional \(O((q+1)(B_*+H+d+\log(q+2)))\) guard bits and a sufficiently large absolute constant, achieves (10). This follows inductively from \(f_j=(u_j-\sum_{i=1}^j d_i f_{j-i})/d_0\). First approximate \(d_0\) to less than half its known lower bound. Factorials, finite powers and all rounded intermediate dyadics have polynomial bit length in (3). No approximate pole becomes an exact algebraic Taylor coefficient.

Sum each \(t(c)^j=((2c-l-u)/(u-l))^j\), \(j\le q\), exactly over \(l\le c\le u\). Ordinary powers and the integer binomial-basis summation identity give rational answers of polynomial bit length in \(q,\log M\). Multiply by the dyadic Taylor coefficients and add exactly. Cancellation in these signed or complex polynomial sums is harmless because (9)–(10) are uniform pointwise error budgets. At most \(M\) sites are summed, including singletons, so there remains ample error allowance for final rounding to \(2^{-p}\). The panel, degree and precision estimates prove (3).

## Divisor-step progressions and conditional sampling

The source also handles a supplied progression \(c=r+Jt\), \(J\mid M\), intersected with a written label interval, without numerical dependence on \(J\). First reduce its representative to \(0\le r<J\), shifting the integer parameter accordingly. Require (1) only on the admitted progression sites. It is a rotated grid of order \(n=M/J\):
\[
                  e(c/M)=e(r/M)e(t/n).
 \tag{12}
\]
Rotate the acquired pole projections. Their required accuracy is \(O(1/n)\), so the \(O(1/M)\) preparation is more than sufficient. Evaluate the original \(U,D\) at rotated panel centers in (11); no exact dyadic representation of rotated coefficients is assumed. Their magnitudes and leading-coefficient modulus are unchanged. The bounds hold with \(n\le M\), and the admitted subgrid has the supplied gap. For \(M=3^m\), \(m\ge1\), unit labels are the disjoint union of \(c\equiv1,2\pmod3\); intersecting with an interval therefore costs two such calls. General unit masks need their own arithmetic invoice. A written disjoint list of progressions costs its actual list length.

Suppose the actual weights on the admitted interval or disjoint progressions are real and nonnegative. Supply a rational \(Z_*>0\) with \(Z_*\le Z\), where \(Z\) is their total mass. Their normalized law can be sampled to total variation error \(\epsilon\) in polynomial work with the additional parameters \(\log^+(1/Z_*)\) and \(\log(1/\epsilon)\). Obtain every requested binary child mass to deterministic absolute error
\[
 \nu\le\frac{\epsilon Z_*}{16M(\lceil\log_2 M\rceil+1)}.
 \tag{13}
\]
Take real parts, clip negative rounded masses to zero, and use exact rational coins. If both clipped masses vanish, take either child. At each depth, the counterfactual total numerical error is at most \(2M\nu\). Averaging the conditional transition error under the true path law and telescoping the kernels bounds total variation by \(2(\lceil\log_2 M\rceil+1)M\nu/Z<\epsilon\). Only \(O(\log M)\) interval queries are performed; for a progression list, charge its length in each query. This is the same error argument as [fixed-precision tree sampling](shifted-frequency-prefix-vectors-and-ternary-sampling.md), now with an actual interval terminal. Positivity alone is not used to infer \(Z_*\).

The theorem concerns one rational function of one written circle coordinate. A pushforward through a noninjective modular map introduces its actual fiber multiplicities, which (2) does not silently count. An explicitly supplied histogram on disjoint progressions can be summed with its written coefficients and cancellation guards. A supplied bijection with an acquired inverse can transport the conditional sampler. No factor visibility or useful rational weight is provided. In particular a two-variable inverse-graph ratio, and the sum of local matrix inverses on that graph, remain separate acquisition problems.


---

# Addendum: acquiring rational grid gaps and positive normalization

This addendum removes the supplied denominator-gap promise from the rational interval source when the coefficients are given exactly at ordinary rational height. It also acquires a normalization lower bound for a nonzero, nonnegative rational weight. It concerns one cyclic phase variable. It does not acquire rational functions of two independent phases on an inverse graph. The gap argument was proposed by the root agent and independently checked in the analytic and convex reviews.

## Input height and the primary logarithm bound

Let \(M\ge1\) be an integer in binary. Let \(P\in\mathbb Q(i)[Z]\) have degree at most the numerical parameter \(d\). Initially suppose every real and imaginary coefficient component is \(n/2^e\), with
\[
                  |n|<2^H,\qquad 0\le e\le H,\qquad H\ge1.       \tag{1}
\]
Thus \(H\) charges the ordinary numerator and denominator bit lengths; it is not merely the bit length of a binary scale exponent. For general Gaussian-rational coefficients, first write \(P=A/Q\), with \(A\in\mathbb Z[i][Z]\) and a positive integer \(Q\), and enlarge \(H\) until \(Q\le2^H\) and all real and imaginary coefficients of \(A\) are at most \(2^H\) in modulus. Arbitrary individual denominators can require \(O(dH_{\rm input})\) height here. The same bounds below apply, using \(Q\) in place of \(2^H\) in the clearing step. Laurent polynomials are first multiplied by a monomial; their absolute values on the unit circle are unchanged and their resulting numerical degree is charged.

The primary input is Matveev, *An explicit lower bound for a homogeneous rational linear form in the logarithms of algebraic numbers. II*, Izvestiya: Mathematics 64 (2000), pp. 1218–1219, equations (1.4), (2.4), and Corollary 2.3, equation (2.6). The [official record](https://www.mathnet.ru/eng/im314) identifies the paper; its [full-paper mirror](https://www.scribd.com/document/1000307340/An-Explicit-Lower-Bound-for-a-Homogeneous-Rational) exposes the primary text.

In the paper's notation, for a nonzero linear form \(\Lambda=\sum_{\ell=1}^n b_\ell\log\alpha_\ell\), with integer coefficients \(b_\ell\) and arbitrary fixed nonzero complex logarithms in a number field of degree \(D_f\), one may use
\[
 \log|\Lambda|>
 -C_1(n,\kappa)D_f^2\!\prod_{\ell=1}^n A_\ell
             \log(eD_f)\log(eB_*),\quad
 A_\ell\ge\max\{D_fh(\alpha_\ell),|\log\alpha_\ell|,0.16\},
 \quad B_*=\max_\ell|b_\ell|.                                    \tag{2}
\]
Here \(\kappa\) is one or two according as the field is real or not, and
\[
 C_1(n,\kappa)=\min\{\kappa^{-1}(en/2)^\kappa30^{n+3}n^{3.5},
                         2^{6n+20}\}.
\]
In particular \(n=2\) permits \(C_1\le2^{32}\), including complex logarithms. No independence or reality hypothesis is being imported from a special real-logarithm version.

## An explicit gap at every nonzero cyclic-grid value

For \(d\ge1\), put
\[
 \begin{split}
 S&=H+\lceil\log_2(d+2)\rceil+1,\qquad
 L=\lceil\log_2(M+2)\rceil+1,\\
 P_0&=2^{46}(d+1)^4SL,\qquad
 \Gamma=H+dP_0,\qquad \delta_P=2^{-\Gamma}.                       \tag{3}
 \end{split}
\]
If \(P\) is not zero, then every \(M\)-th root of unity \(\zeta\) for which \(P(\zeta)\ne0\) satisfies
\[
                              |P(\zeta)|\ge\delta_P.              \tag{4}
\]
For a nonzero constant polynomial use \(\delta_P=2^{-H}\). The exponent in (3) is a computable integer polynomial in the numerical degree, ordinary coefficient height, and \(\log M\).

Here is a proof, including the degree dependence. Clear \(2^H\) from \(P\), obtaining \(A\in\mathbb Z[i][Z]\) with each real and imaginary coefficient at most \(2^{2H}\) in absolute value. The coefficient-conjugate product \(A(Z)\overline{A}(Z)\) is a nonzero integer polynomial of degree at most \(2d\), with coefficient absolute values at most \(2^{4H+1}(d+1)\). The standard factorization formula for Mahler measure and the bound by the coefficient Euclidean norm show that every root \(\alpha\) of \(P\) has
\[
                [\mathbb Q(\alpha):\mathbb Q]\le2d,\qquad
                               h(\alpha)\le4S.                  \tag{5}
\]
Conjugating coefficients here is solely a height bound; it will not be used to decide which original polynomial values vanish.

First suppose \(\alpha\) is nonzero and is not a root of unity. If \(|\alpha-\zeta|\ge1/(4M)\), the bound \(2^{-P_0}\) is immediate. Otherwise choose the principal logarithm of \(\alpha\) and a signed integer \(j\) consistent with its branch near \(\zeta\). Then
\[
 \Lambda=M\log\alpha-2j\log(-1)=M\operatorname{Log}(\alpha/\zeta)
             \ne0,\qquad |\Lambda|\le2M|\alpha-\zeta|,
 \qquad |2j|\le2M.                                               \tag{6}
\]
The local logarithm on the right is the one near zero. This choice covers grid points beside the principal branch cut. Since the root is near the unit circle, \(|\log\alpha|<4\). Apply (2) with \(n=2\), the field \(\mathbb Q(\alpha)\), \(A_1=16(d+1)S\), and \(A_2=4\). We have
\(\log(eD_f)\le d+1\), \(\log(eB_*)\le2L\), and hence
\[
                  -\log_2|\Lambda|
                         <2^{42}(d+1)^4SL.
\]
The additional factor \(2M\) in (6) fits strictly inside \(P_0\). Thus \(|\alpha-\zeta|\ge2^{-P_0}\). A root at zero is distance one from the grid.

If \(\alpha\) is a root of unity of order \(k\), then
\(\varphi(k)\le2d\). The elementary product formula gives
\(\varphi(k)^2/k\ge1/2\), so \(k\le8d^2\). Distinct \(k\)-th and \(M\)-th roots have angular separation at least \(2\pi/(kM)\), and their chordal distance is at least \(4/(kM)\). This includes roots that belong to the full \(M\)-grid but are excluded from the queried set. Every unequal torsion-grid pair therefore also has distance at least \(2^{-P_0}\). Finally the nonzero leading coefficient of \(P\) has modulus at least \(2^{-H}\). Multiplying these bounds over all roots, with multiplicity, proves (4).

## Exact admitted-grid pole testing

Suppose the admitted set is a written disjoint list of canonical intervals or arithmetic-progressions of labels modulo \(M\); each progression has a supplied step dividing \(M\). Its cardinality and membership tests use binary integer arithmetic.

All possible grid zeros of \(P\) are acquired without enumerating \(M\) labels. Enumerate \(k\le8d^2\) with \(k\mid M\), and each primitive numerator \(a\bmod k\). Test \(P(e_k(a))=0\) by exact arithmetic in
\(\mathbb Q(\zeta_{\ell})\), where \(\ell=\operatorname{lcm}(k,4)\le4k\): represent both \(i\) and \(e_k(a)\) as powers of \(\zeta_\ell\), and reduce modulo the cyclotomic polynomial \(\Phi_\ell\). These polynomials, their factorizable numerical indices, and their coefficient heights are polynomially bounded in \(d\). Each primitive root corresponds to the single canonical label \(c=aM/k\bmod M\). Check whether that label is admitted. This procedure is polynomial in \(d,H,\log M\) and the written list length, with no factorization of \(M\). Testing the original \(P\), rather than only \(A\overline A\), avoids adding the zeros of its coefficient conjugate.

Applied to a denominator \(D\), this either identifies an admitted pole or supplies the explicit gap (3)–(4) for every admitted label. If removable singularities are to be admitted, first cancel \(\gcd(U,D)\) over \(\mathbb Q(i)\) in the rational function \(U/D\), and recompute an ordinary height bound for the resulting polynomials. An identically zero denominator is rejected. Poles outside the admitted set cause no rejection. The rational interval source may therefore replace its supplied positive gap by this computed one. Its bit invoice remains polynomial in degree, ordinary coefficient height, requested bits, \(\log M\), and the list length.

## Positive normalization without a supplied lower bound

Retain the hypothesis that \(w(c)=U(e_M(c))/D(e_M(c))\) is real and nonnegative on the admitted set, and suppose the denominator has passed the pole test. This addendum does not infer that sign promise from an approximate evaluation. Empty sets and \(U\equiv0\) have zero mass.

Whether every admitted numerator value is zero is decidable. If the number of distinct admitted labels exceeds \(\deg U\), a nonzero \(U\) cannot vanish at all of them. If the number is at most \(\deg U\), enumerate those labels and test exact zeros as above. Alternatively count the intersection with the complete list of numerator grid zeros. Disjointness ensures the cardinality statement is literal; duplicated lists require first resolving their declared multiplicities.

If at least one numerator value is nonzero, apply (4) to \(U\), obtaining a bound \(\delta_U\). Under (1), or the stated common-denominator normalization,
\[
 |D(e_M(c))|\le2^{H+1}(d+1),\qquad
 Z=\sum_c w(c)\ \ge\
       Z_*:=\frac{\delta_U}{2^{H+1}(d+1)}>0.                      \tag{7}
\]
Thus \(\log_2(1/Z_*)\) is polynomial in the written parameters. If the source uses an average divided by \(M\), divide \(Z_*\) by \(M\) as well. No cancellation is used in (7): it is the mass of one positive admitted word.

The interval source's finite-accuracy subtree sampler can now use this acquired \(Z_*\). For total-variation error \(\epsilon=2^{-b}\), allocate \(\epsilon/2\) to its numerical subtree errors. To make the random-bit work bounded, put \(h_M=\lceil\log_2 M\rceil\) and round every computed rational conditional probability to a multiple of \(2^{-B_c}\), with \(B_c=b+\lceil\log_2(4(h_M+1))\rceil\). Use exactly \(B_c\) independent fair bits for that transition. At most \(h_M\) transitions add at most \(h_M2^{-B_c}\le\epsilon/4\) total variation by coupling. Rational probability rounding has polynomial bit cost. This gives a bounded-work approximate normalized law with total error below \(\epsilon\). No exact-law or lazy-coin assertion is made here. These one-phase operations still do not contract an arbitrary bivariate rational denominator on the complete inverse graph, and do not establish all-input \(L[1/4,O(1)]\) factoring.
