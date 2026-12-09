# Physical and modular sums on the dyadic inverse permutation

Let \(M=2^m\), \(m\ge3\), and let \(N\) be odd. For each odd \(1\le x<M\), take the unique \(1\le y<M\) with \(xy\equiv N\bmod M\). Write \([s]_M\) for the residue in \([0,M)\). Two generating polynomials are
\[
 P_N(t)=\sum_x t^{x+y},\qquad Q_N(t)=\sum_x t^{[x+y]_M}.
\]
The complete coefficient table of \(Q_N\) has an \(O(m)\)-progression representation computable in polynomial bit time. A single coefficient of \(P_N\) is also computable in polynomial time. Computing a prefix of its coefficients is a different operation. Below we give an exact prefix algorithm with a cost depending on the 2-adic valuation of the discriminant. We also show that a factor-two reading of \(P_N(1/16)\) at one prescribed modulus yields a proper divisor of every odd nonsquare composite \(N\). The distinction matters even when the modular table is known at arbitrarily many precisions.

## The physical scalar

For the receiver take \(N\ge 9\) composite and nonsquare, \(L=\operatorname{bitlen}N\), and \(m=2L+2\). Even numbers, prime inputs and perfect squares have direct preprocessing. All ordered divisor pairs of \(N\) are present. Every other word has \(xy\ge N+M\), hence \(x+y>2\sqrt M\). Let \(s_*\) be the least true divisor-pair sum. It is at most \(N+1\), and it is attained on a proper pair since \(p+q<pq+1\) for \(p,q>1\). Exactly two ordered words realize \(s_*\). Every sum is even, and each true sum has at most two words by the quadratic \(X^2-sX+N=0\).

The geometric tail over higher true sums and the entire false contribution give
\[
 1\le \frac{P_N(1/16)}{2\,16^{-s_*}}
 \le 1+\frac1{255}+\frac{M}{4}\,16^{\,N+1-2\sqrt M}<1.01 .
\]
Indeed \(\sqrt M=2^{L+1}\) and \(N+1\le2^L\). From a factor-two scientific reading \(\widetilde P\), round \(-\log_{16}(\widetilde P/2)\) to the nearest integer. Its error before numerical evaluation is below \(0.26\); a further absolute error \(1/8\) suffices. The exponent of the reading takes \(O(L)\) bits. The verified integer roots at \(s_*\) give the factor pair. By the reflection \((x,y)\mapsto(M-x,M-y)\), \(P_N(t)=t^{2M}P_N(1/t)\). Two other sufficient readings are
\[
 \nu_2(P_N(2))=s_*+1,\qquad
 \lfloor\log_2 P_N(16)\rfloor=4(2M-s_*)+1 .
\]
The first equality uses the even spacing of the exponents and leading coefficient two. Each reading specifies the required output precision without expanding the integer or the polynomial. The aggregate needed for the coarse scientific reading remains to be acquired. [A different scalar using reciprocal coordinates](divisor-sums-on-the-complete-dyadic-inverse-permutation.md)

## All modular bins at once

For \(c=2u\), \(0\le u<M/2\), its multiplicity is the number of roots
\[
 (x-u)^2\equiv D=u^2-N\pmod {2^m}.
\]
Every root yields an odd \(x\), since \(x(2u-x)\equiv N\). Odd labels have multiplicity zero. If \(D=0\bmod M\), the multiplicity is \(2^{\lfloor m/2\rfloor}\). Otherwise only valuations \(\nu_2(D)=2j<m\) can contribute. Put \(k=m-2j\) and \(\ell=2j+\min(k,3)\). The test and multiplicity are
\[
 u^2\equiv N+2^{2j}\pmod {2^\ell},\qquad
 2^j\begin{cases}1&k=1,\\2&k=2,\\4&k\ge3.\end{cases}
\]
Dividing \(D\) by \(2^{2j}\) leaves an odd unit, which must equal \(1\bmod 2^{\min(k,3)}\). Its square roots have respectively one, two or four residues modulo \(2^k\), each with \(2^j\) lifts for \(x-u\).

For each \(j\) the test on \(u\) is a *fixed* square-root congruence. Its solutions comprise at most two arithmetic progressions after merging lifts, also when \(N+2^{2j}\) is even. For a zero right-hand side the solution is the multiples of \(2^{\lceil\ell/2\rceil}\). For a nonzero right-hand side strip its valuation, discard an odd valuation, and solve the remaining odd-unit square equation. Once the unit modulus reaches \(8\), its four roots are two opposite classes at half that modulus. A root lifts one bit at a time by testing both successors of the at most four unit residues. Restoring the stripped power and clipping to \(0\le u<M/2\) gives the progressions. Apply the same procedure to \(u^2=N\bmod M\) for the zero-discriminant case. Multiplication by two converts these to label progressions. The tests are disjoint, so all descriptions together use \(O(m)\) weighted progressions, with polynomial work and polynomial bit heights. Interval counts follow directly. At \(t=1/16\) each progression contributes a geometric sum and can be added to any prescribed relative binary accuracy in polynomial work in \(m\) and the requested bit count, using a scientific exponent. [Earlier single-feature fiber calculation](semiprime-recovery-2026-12-01/affine-feature-heat-bath-on-a-dyadic-product-guard.md)

The least occupied modular label is at most 62. For \(N=7,3\bmod8\) take \(u=0,2\), respectively. For \(N=5\bmod8\) choose \(1\le u\le7\) with \(u^2=N+4\bmod32\). For \(N=1\bmod8\) choose \(1\le u\le31\) with \(u^2=N+16\bmod128\). The choices exist by the odd-unit square criterion and the symmetry of the roots. The resulting \(D\) is an odd square unit times \(1,4,\) or \(16\) in the 2-adics. Reduce the label modulo \(M\) if necessary. Thus \(Q_N(1/16)\ge16^{-62}\), whereas at the receiver modulus \(P_N(1/16)\le2.02\,16^{-2\sqrt N}\).

There is an exact information loss on one infinite class. If \(N=3\bmod4\), for every \(m\ge3\) the entire modular histogram is
\[
 [t^c]Q_N=4\,\mathbf1_{\{c=N+1\bmod8\}}\quad(0\le c<M).
\]
Odd \(x,y\) have opposite classes modulo four. For \(4\mid c\), \(D=(c/2)^2-N\) is odd and has four roots exactly when \(D=1\bmod8\), giving the displayed rule. For odd \(a\), even after marking \(x=a\bmod2^s\), \(2\le s<m\), the histogram is two on the single progression \(c=a+N/a\bmod2^{s+1}\) and zero elsewhere. Indeed for \(x,x'\) in that class the difference of the two labels is \((x-x')(1-N/(xx'))\) 2-adically, and the second factor has exact valuation one. This makes the induced map on the \(2^{m-s-1}\) labels a bijection from input classes modulo \(2^{m-1}\), each with two lifts. Marking low bits of \(y\) too reduces to intersecting two classes for \(x\) by modular inversion. These identities apply to the specified measurements. They leave all arithmetic using the full input \(N\) available.

The reflection also prices a class of physical carry readings. For any folded mark with \(W(r)=W([-r]_M)\), put \(r=[x+y]_M\) and \(e=\lfloor(x+y)/M\rfloor\). Reflection pairs the two carry values at nonzero labels, while at label zero every word has \(e=1\). Thus
\[
 \sum_x eW(r)=\frac12\left(\sum_x W(r)+[t^0]Q_N\,W(0)\right).
\]
This acquires the carry-weighted sum whenever the indicated folded reading is acquired, for example on a union of intervals invariant under reflection. A search for the least physical label requires distinguishing the orientations.

## The physical carry on a discriminant stratum

Write \(a_s=[t^s]P_N\). For \(0<c<M\) the folded table gives \(a_c+a_{M+c}=a_c+a_{M-c}\). At \(c=0\) it gives \(a_M\). For one even \(c=2u>0\), \(a_c\) counts precisely the roots with \(1\le x<2u\). Counting a constant number of root progressions in this interval is polynomial bit work. The upper physical bin follows by subtraction. The empty physical bin \(a_0\) is zero.

Here is an aggregate for any interval of lower physical labels on the stratum \(k=m-2j\ge3\). Put
\[
 b=\lceil m/2\rceil+j,\qquad B=2^b,\qquad R=2^{m-j-1}.
\]
Partition the admissible \(u\)'s into classes \(u=u_0+Bn\), \(0\le u_0<B\). These classes lie in the stratum by \(b+1\ge2j+3\), which makes \(u^2\bmod2^{2j+3}\) invariant. For \(j\ge1\) the admissible bases are the lifts or projections of at most four odd roots modulo \(2^{2j+3}\), with duplicates merged. For \(j=0\) use the residue test modulo eight. The total number of base classes constructed is \(O(1+2^{b-2j})=O(2^{\lceil k/2\rceil})\). For each occupied class choose a root \(z_0^2=u_0^2-N\bmod M\) with \(\nu_2(z_0)=j\), and take
\[
 \gamma=2^{b-j}u_0(z_0/2^j)^{-1}\pmod R .
\]
Then \(2z_0\gamma=2Bu_0\bmod M\) and both \(\gamma^2\) and \(B^2\) vanish modulo \(M\). Here \(m-j-1\ge\lceil m/2\rceil\) by \(k\ge3\). Expansion gives the complete, disjoint root classes
\[
 x\equiv X_\pm(n)=u_0+Bn\ \pm(z_0+\gamma n)\pmod R .
\]
Indeed the displayed square identity supplies one root with valuation \(j\) for \(x-u\); its two signs modulo \(R\) supply all roots by the unit-square calculation. An interval of positive lower labels clips \(n\) to an integer interval. For each sign its count on that interval is
\[
 \sum_n\left(
 \left\lfloor\frac{2(u_0+Bn)-1-X_\pm(n)}R\right\rfloor-
 \left\lfloor\frac{-X_\pm(n)}R\right\rfloor
 \right).
\]
Each term is an affine floor sum. For completeness, translate to \(0\le n<h\) and reduce the slope and intercept modulo \(R\), adding the quotient contributions explicitly. For \(0<a<R,0\le v<R\), with \(J=\lfloor(a(h-1)+v)/R\rfloor\), interchange the counts of integers \(1\le i\le(an+v)/R\). This gives \(hJ-\sum_{i=1}^J\lfloor(Ri-v+a-1)/a\rfloor\). The new denominator is \(a\), and reducing the new slope uses the Euclidean algorithm. Empty intervals, zero slope and \(J=0\) terminate. This costs polynomial bit work per chart. For \(k=1,2\) and for \(D=0\bmod M\) the possible \(u\)'s themselves are \(O(1)\) odd unit roots at full or near-full modulus when \(j\ge1\); the remaining bounded moduli can be handled directly. Ordinary single-bin counting suffices there.

Consequently a physical interval count on one stratum costs \(O(2^{\lceil k/2\rceil}\operatorname{poly}(m))\), including discovery. A physical prefix across all strata costs \(O(2^{\lceil m/2\rceil}\operatorname{poly}(m))\). Upper labels use folded subtraction, and binary search on lower prefixes finds their first occupied bin at the same cost up to polynomial factors. At the large receiver modulus the low-valuation strata still have a numerical invoice. On each refined chart, the physical sheet is described by affine inequalities in the two integer variables \(n\) and the lift index of \(X_\pm(n)\). Combining those charts before enumerating their base classes remains an open operation for this approach.

One more modular bit alone gives a different reading. Fix a folded label \(r\), write \(x+y=r+cM\) with \(c=0,1\), and choose a product key \(N'\bmod 2M\) satisfying \(N'\equiv N\pmod M\). A lift \(x+\alpha M,y+\beta M\) satisfies \(\alpha+\beta=(N'-xy)/M\bmod2\). Its upper label bit is therefore
\[
 c+\alpha+\beta=\frac{N'-x(r-x)}{M}\pmod2 ,
\]
since \(x\) is odd and \(xy=x(r-x)+cxM\). This is the lifting condition of the folded quadratic. The canonical-sheet test above still needs the root-position inequality. [Related inverse-rectangle carry calculations](parity-of-inverse-rectangles-near-multiplicative-translates.md)
