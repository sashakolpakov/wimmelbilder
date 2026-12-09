# Affine-orbit traces of products of rational phases

Let \(e_n(y)=\exp(2\pi i y/n)\). On the integer box \(0\le t_j<P_j\), \(1\le j\le k\), take the \(r\) angles

\[
       Z_i=e_{n_i}(y_i),\qquad y_i=[a_i\cdot t+b_i]_{n_i}.
\]

Brackets mean the representative from \(0\) through \(n_i-1\). The periods, slopes and offsets are binary integers, with \(P_j,n_i\ge1\). Coordinates may be correlated, and every parameter tuple counts once. With \(r,k\) fixed, the following traces are computable to absolute error \(2^{-b}\) in deterministic bit time polynomial in the input lengths, \(b\), the numerical degrees and the bit-accuracy guards specified below.

* The weight can be a Gaussian-rational linear combination \(F\) of explicitly written products of univariate rational functions of the individual \(Z_i\). Charge the ordinary bit heights of its outer coefficients. Binary frequencies belong in the angle map. Each rational function is given by Laurent polynomials of charged numerical degree, with Gaussian rational coefficients of ordinary bit height.
* More generally the weight can be \(F/D\), where \(D=\lambda+\sum_\ell c_\ell B_\ell\), \(\lambda,c_\ell\) are nonnegative rationals, and each \(B_\ell\) is another written product of univariate factors. Each product \(B_\ell\) is promised to be real and nonnegative at every occupied tuple. Supply \(D\ge2^{-g}\) there. Individual factors within \(B_\ell\) may be complex. For example, \(D=\lambda+|1-Z_1|^2+|1-Z_2|^2\) has this form.

For each univariate factor, clear Laurent monomials, cancel the polynomial gcd exactly and fix a numerator and denominator in ordinary powers. Require each resulting denominator to have modulus at least \(2^{-g_0}\) at the occupied points, using a supplied common guard. This assigns the continuous value to a removable univariate singularity. A genuine pole at an occupied point requires a different, regular representation before this result applies. An identically zero numerator gives a zero factor immediately. All occurrences and degrees in a product are charged, including repetitions. A single factored denominator \(E=\prod E_j(Z_{i(j)})\) of Laurent polynomials can instead supply \(|E|\ge\delta\). Each uncancelled \(E_j\) then has the guard \(\delta/\prod_{h\ne j}\max(1,\|E_h\|_1)\) on the orbit, and exact rescaling or gcd cancellation can be accounted for with the coefficient norms of the removed factors. The running time is polynomial in \(g_0,g\), so it allows exponentially small supplied lower bounds.

## Panels on each angle axis

Use all nonzero numerator and denominator roots from the reduced factors on an axis as landmarks. Extra conjugate roots may be included. For each such root \(\alpha\), compute \(n_i\arg(\alpha)/(2\pi)\) modulo \(n_i\) to circular error \(1/8\). This costs polynomially many bits. Clearing denominators and taking the product with the coefficientwise conjugate gives an integer polynomial for root isolation. Strip its zero roots. A Cauchy bound for its reversed polynomial gives \(|\alpha|\ge2^{-\operatorname{poly}(\text{degrees, heights})}\), so absolute root refinement with an additional \(O(\log(2n_i))\) bits suffices for the argument. [Mehlhorn, Sagraloff and Wang, *From Approximate Factorization to Root Isolation*](https://www.algebra.uni-linz.ac.at/people/mkauers/risc-stuff/issac2013usb/papers/p283-sagraloffA.pdf)

Let \(d_*\) bound the sum of all numerator and denominator degrees in any one product, counting occurrences. Take \(A=256(1+d_*)\). Bisect the ordered integer indices \(0,\dots,n-1\) of an axis into consecutive halves. For an interval of \(\ell\) indices with midpoint \(c\), stop at a singleton. Otherwise stop if \(\ell\le n/(4A)\) and every approximate landmark has circular distance greater than \((A+3)\ell+1\) from \(c\), measured on the period \(n\). This is a rational comparison. With \(L\) landmarks the number of resulting panels is \(O((1+A)(1+L)(1+\log n))\). At a fixed depth the complete bisection has lengths differing by at most one. While the width test fails there are \(O(A)\) such wide intervals. Each landmark can prevent acceptance of only \(O(A)\) further intervals at that depth. This bound includes the two sides of the circular seam.

On a nonsingleton panel allow complex \(w\) with \(|w-c|\le2\ell\) and set \(Z=e_n(w)\). For every nonzero landmark the real angle remains at circular distance at least \(A\ell\) from its argument, measured in the \(w\) coordinate. The distance from \(Z\) to the ray through \(\alpha\) gives

\[
              \left|\frac{Z}{Z-\alpha}\right|\le \frac{n}{4A\ell}.
\]

Indeed for angular separation up to \(\pi/2\) use \(\sin\theta\ge2\theta/\pi\). For larger separation the ratio is at most 1. For \(\alpha=0\) it is exactly 1 and the width test still gives the bound. The logarithmic derivative of each factor \(Z-\alpha\) with respect to \(w\) is \(2\pi i Z/[n(Z-\alpha)]\).

Now take any Cartesian product of panels containing an orbit point \(y^*\). Hold singleton coordinates fixed at their attained values. For each remaining coordinate the segment from \(y_i^*\) to a point of its disk has length at most \(5\ell_i/2\). Integrating the last derivative for every root and pole, with multiplicity and sign, proves

\[
     B(w)=B(y^*)\exp(u),\qquad |u|\le 5\pi d_*/(4A)<1/20
\]

for any written product \(B\) nonzero at \(y^*\). If \(B(y^*)=0\), the zero comes from an identically zero factor or a fixed singleton coordinate, so \(B\) vanishes throughout that polydisk. The bound also applies to a single reduced denominator polynomial. In particular each univariate divisor stays at modulus at least \(2^{-g_0}/2\), and \(\operatorname{Re}D(w)\ge D(y^*)/2\ge2^{-g}/2\). This uses positivity only at the actual reference point and does not require deciding whether a singleton numerator vanishes. For \(F\), sum the absolute coefficient-weighted product bounds. At \(y^*\) each factor is bounded by its numerator one-norm times \(2^{g_0}\). This supplies a computable uniform bound \(C\ge1\) for the full weight on each occupied polydisk, with \(\log C\) polynomial in the charged data. In the product-only case take \(D=1\).

## Summing the local approximations

For a Cartesian panel with endpoints \(L_i,U_i\), impose

\[
       0\le t_j\le P_j-1,\qquad
       L_i\le y_i=a_i\cdot t+b_i-n_i h_i\le U_i,\qquad h_i\in\mathbb Z .
\]

These are bounded rational polytope constraints in \(k+r\) integer variables. The quotients \(h_i\) are unique once \(t\) is fixed. Count sites to skip empty panels before any division at a singleton. A witness for a nonempty panel can also be found by coordinate bisection and counting, though only its existence was needed for the bound.

Scale each nonsingleton axis by \(u_i=(y_i-c_i)/\ell_i\). The analytic bound \(C\) holds on \(|u_i|\le2\), and the occupied real sites satisfy \(|u_i|\le1/2\). Cauchy's estimate bounds the Taylor coefficient of multi-index \(\nu\) by \(C2^{-|\nu|_1}\). Put \(V=\prod_jP_j\). Truncating at degree \(T=O(1+b+\log(2V)+\log C+r)\) per axis, with sufficient constant slack, gives pointwise error below \(2^{-b}/(4V)\) by the product geometric tail. Compute the retained coefficients on unit-radius circles by a tensor discrete Fourier average with \(K>T\) nodes per axis. Coefficient aliases come only from \(\nu+K h\), \(h\ge0,\ h\ne0\), and their absolute sum is at most \(C[(1-2^{-K})^{-r}-1]\). Taking \(K=O(T+r\log(T+2))\) with sufficient slack, and rounding the retained coefficients with the same pointwise error budget, gives total error below \(2^{-b}/V\) per site. The case of all singleton coordinates is direct point evaluation.

On these circles the elementary exponentials and all polynomial factors are evaluated at polynomial bit precision. Indeed \(|Z_i|\le e^{4\pi}\), the denominator lower bounds above apply, and the number and coefficient heights of written operations are charged. The sample locations can be rounded inside the larger polydisk, where Cauchy's derivative estimate controls the error. The \(K^r\) samples and the change from normalized variables to rational polynomials in \((t,h)\) have polynomial bit cost at fixed \(r,k\). Sum each resulting polynomial exactly on its polytope. Fixed-dimensional polynomial-weighted lattice generating functions have cost polynomial in the numerical polynomial degree and the input length, including specialization at one by residues. Clear rational denominators and use linearity for complex weights. The disjoint panels cover at most \(V\) parameter tuples, which gives the requested total error. [De Loera, Hemmecke, Köppe and Weismantel, Lemma 3.1 and the specialization in the proof of Lemma 3.3](https://www.math.ucdavis.edu/~deloera/RECENT_WORK/fptasNLIP.pdf#page=3)

An extra binary-frequency numerator character on an affine orbit can be handled by one more affine coordinate and the linear function \(Z\) on that coordinate. A written sum of such marks can be processed one term at a time, charging its length. The number of simultaneous angle axes and the lattice dimension enter the proof separately through the Cartesian panels, tensor approximation and lattice sum.

## Binary harmonics of a ternary master phase

For \(M=3^m\), let \(X(x)=(x,N/x)\) on the units modulo \(M\). Fix a master \(f(x)=v\cdot X(x)\). Consider the preceding weight with \(Z_i=e_M(k_i f(x)+b_i)\) for arbitrary binary \(k_i,b_i\). Both its full trace and its trace on any named low ternary prefix of \(x\) have polynomial bit cost for fixed \(r\).

The push-forward of a prefix by \(f\) is a list of \(O(m+1)\) full residue classes with known constant multiplicities. Briefly, remove the common power of 3 from the two coefficients of the master and reduce the modulus, counting lifts. Write the reduced primitive phase as \(A'x+B'/x\). On a ball \(x=c\bmod 3^j\) in the primitive problem modulo \(3^a\), let \(u=\min(a,v_3(A'-B'/c^2))\). If \(u<j\), the identity \(f(x)-f(x')=(x-x')(A'-B'/(xx'))\) gives a full image class modulo \(3^{\min(a,j+u)}\) with uniform multiplicity. If \(u\ge j\) and \(2j\ge a\), the image is constant. Otherwise split into three children. At most two balls at each depth split, since \(A'c^2=B'\bmod 3^j\) has at most two unit roots for primitive coefficients. Constant phases and prefixes already fixed after the initial reduction are evaluated directly. Restoring the common power of 3 gives complete image classes in the original modulus. On each class write \(f=c_0+Jt\), \(0\le t<M/J\), and apply the affine-orbit algorithm with \(y_i=[k_i(c_0+Jt)+b_i]_M\). The multiplicities have at most \(O(\log M)\) bits, and the accumulated error is budgeted by their sum. [Cyclic phase grids, including the full prefix and lift calculation](rational-traces-on-cyclic-phase-grids.md)

The same calculation applies to a fixed number of angles \(e_M(k_i S(x,N/x)+b_i)\) of **one scalar circuit output**. Here \(M=d_0 3^h\), \(\gcd(M,N)=1\), and \(d_0\) is charged numerically. The straight-line circuit uses integer constants, ring operations, binary nonnegative powers and inverses of units on the whole unit graph. A Boolean prescreen may use equalities of such circuits modulo divisors of \(M\), including an operand prefix. The canonical-output theorem computes a polynomial-size list of progressions \(c+Jt\), \(0\le t<M/J\), each with constant input multiplicity \(w\). On each progression use the affine-orbit algorithm at angles \(e_M(k_i(c+Jt)+b_i)\), multiply by \(w\), and add over the list, including overlapping output progressions. Per-progression error \(2^{-b}/(1+\sum w)\) suffices. The cost also charges the circuit and prescreen descriptions, constant heights and exponent bit lengths. [Canonical output intervals for modular arithmetic circuits](canonical-output-intervals-for-modular-arithmetic-circuits.md#a-decomposition-with-a-conditional-inverse)

For the ternary modulus \(M=3^m\), suppose the written axes are \(e_M(v_i\cdot X(x)+b_i)\). For a charged \(H_0\mid M\), let \(Q=M/H_0\). One can recognize whether the vectors \(v_i\bmod Q\) lie in a common cyclic subgroup, with unrestricted integer multipliers. If they all vanish, the axes are constant on each operand class modulo \(H_0\). Otherwise choose a listed vector \(v\) attaining the smallest 3-adic valuation among all coordinates. Divide \(v\) and each \(v_i\) by this common power of 3, and reduce the modulus accordingly. An invertible coordinate of the reduced \(v\) determines the only candidate multiplier in the reduced modulus. Test the other coordinate. To see completeness, suppose \(v_i=k_iw\) in a common cyclic subgroup. The vector with smallest coordinate valuation has a multiplier of smallest valuation among all \(k_i\) modulo the order of \(w\). This element generates the subgroup spanned by the list, since that order is a power of 3.

For a passing list take representatives \(v_i=k_i v+Q h_i\bmod M\). On each unit operand class modulo \(H_0\), \(Q h_i\cdot X(x)\bmod M\) is a known constant. Add it to \(b_i\), then use the master prefix trace. For \(H_0=1\) there is one unrestricted branch. For larger \(H_0\) charge its numerical size, along with all bit guards. The same procedure respects a supplied operand prefix by intersecting the nested ternary conditions.

For example, take \(M=3^{4h}\) and the denominator \((3-Z_1-Z_1^{-1})(3-Z_2-Z_2^{-1})\) at the first and \(3^h\)-th harmonics of \(e_M(x)\). Both factors are at least 1. This two-axis presentation has polynomial cost in \(h\). A representation of the *listed frequencies* by indices in \([-d,d]\) of one direction modulo \(Q\) must have \(2d\ge3^h\) whenever \(3^{h+1}\mid Q\), since its frequency differences include 1 and \(3^h\), forcing a unit master and an index difference of valuation \(h\). The assertion concerns that frequency representation, without a lower bound for other algorithms.

## An individual inverse-affine ball

Let \(J\mid M\), \(M\mid J^2\), and take a unit \(c\bmod M\) such that every member of \(x=c+Jt\), \(0\le t<M/J\), is a unit. The two physical residues are affine angle coordinates because

\[
                N/x=N/c-JN c^{-2}t\pmod M .
\]

Every fixed number of written affine frequency directions of \((x,N/x)\) is therefore eligible on this ball, with arbitrary slopes. The algorithm counts the carries through the integer quotients \(h_i\). It also permits an interval restriction on \(t\) by tightening the parameter box.

For a concrete example, \(P_{s,M}(x)=\sum_{v\in\mathbb Z}(x+vM)^{-s}\) for \(s=2,4\) gives, at \(Z=e_M(x)\),

\[
 P_{2,M}(x)=-4(\pi/M)^2 Z/(1-Z)^2,\qquad
 P_{4,M}(x)=\tfrac83(\pi/M)^4 Z(Z^2+4Z+1)/(1-Z)^4 .
\]

These follow from the partial fraction formula for the squared cosecant and its second derivative. On a unit ball with \(N\) also a unit, \(|1-e_M(x)|,|1-e_M(N/x)|\ge4/M\). Removing the known scalar powers of \(\pi/M\) leaves fixed-degree rational factors. Hence the complete \(P_{4,M}(x)P_{2,M}(N/x)\) sum on a named ball has polynomial bit cost. For \(M=2^m\), the choice \(J=2^{\lceil m/2\rceil}\) has \(J/2\) unit balls, so summing all of them costs \(O(\sqrt M\,\mathrm{poly}(\log M,b,\mathrm{bitlen}(N)))\). This agrees with the existing whole-graph bound by an independent physical-coordinate calculation. The extensions here concern correlated affine-orbit weights, binary harmonics of a ternary master, and individual balls. [Periodic inverse kernels and the weighted phase baseline](semiprime-recovery-2026-12-01/periodic-inverse-kernels-and-weighted-phase-baseline.md)
