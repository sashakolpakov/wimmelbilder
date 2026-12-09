# A fixed bivariate rational phase trace for complete factorization

The remaining joint reciprocal operation already has a fixed-degree, all-input test. No growing moment matrix, selected center, compact physical box, or balanced-factor promise is needed. On the complete inverse graph modulo a power of three, one fixed positive rational function of two circle coordinates determines a divisor sum at constant absolute accuracy. Acquiring that trace at the target cost remains open.

This is an explicit ternary phase-coordinate version of the companion's [periodic reciprocal divisor-sum construction](../divisor-sums-on-the-complete-dyadic-inverse-permutation.md). The periodic identity and the divisor-sum receiver are not new here. The purpose is to state the fixed rational function and its precision in the same coordinates as the newly acquired one-phase contractors.

Let \(n\ge2\), \(3\nmid n\), and let \(M\) be the least power of three with \(M\ge64n^2\). Thus \(64n^2\le M<192n^2\), and \(\log M=O(\log n)\). For each unit \(x\bmod M\), put \(y_x=[n/x]_M\in\{1,\ldots,M-1\}\), \(X_x=e^{2\pi i x/M}\), and \(Y_x=e^{2\pi i y_x/M}\). Define the fixed rational function
\[
 {\cal R}(X,Y)=
 -\frac{32XY(1+4X+X^2)}{3(1-X)^4(1-Y)^2},
 \qquad
 T_{M,n}=\sum_{x\in U(M)}{\cal R}(X_x,Y_x).                 \tag{1}
\]
The ordinary bidegrees are at most \((4,2)\); all coefficients are fixed rational constants. There is a single complete unit graph and no operand clipping. The values in (1) are real and strictly positive. A certified absolute-error \(1/16\) estimate of \(T_{M,n}\), followed by polynomial bit work, gives exactly \(\sigma_2(n)=\sum_{d\mid n}d^2\).

## Identity and the alias bound

For \(j=2,4\), write
\[
 W_j(a)=\sum_{k\in\mathbb Z}(a+kM)^{-j}
 \quad (a\not\equiv0\pmod M).
\]
The cosecant partial-fraction identity and two differentiations give, for \(z=e^{2\pi i a/M}\),
\[
 (M/\pi)^2 W_2(a)=-\frac{4z}{(1-z)^2},\qquad
 (M/\pi)^4 W_4(a)=\frac{8z(1+4z+z^2)}{3(1-z)^4}.             \tag{2}
\]
These identities also prove the positivity in (1). Equivalently the second expression is \(\csc^4(\pi a/M)-(2/3)\csc^2(\pi a/M)>0\). [NIST DLMF, cosecant partial fractions, 4.22.4](https://dlmf.nist.gov/4.22.E4)

Let \(A=\sum_{x\in U(M)}W_4(x)W_2(y_x)\). Equations (1)–(2) give \(A=(\pi/M)^6T_{M,n}\). Absolute convergence allows both periodizations to be expanded and rearranged. Every positive pair \((a,b)\) with \(ab\equiv n\) or \(-n\pmod M\) has precisely two sign choices whose signed product is \(n\pmod M\). The two residue classes are distinct because \(M>2n\). All such operands are units, since \(3\nmid n\). Hence
\[
 \frac A2
   =\sum_{\substack{v\ge1\\v\equiv\pm n\ (M)}}
                      \frac{\sigma_2(v)}{v^4}.                \tag{3}
\]
In particular
\[
 B:=\frac{\pi^6n^4}{2M^6}T_{M,n}
    =\sigma_2(n)+E_{M,n},\qquad
 0\le E_{M,n}<\frac{32n^4}{M^2}\le\frac1{128}.               \tag{4}
\]
For completeness, every other positive product in (3) is \(kM+n\) or \(kM-n\), \(k\ge1\), and is at least \(kM/2\). The elementary inequality \(\sigma_2(v)<2v^2\) bounds their combined tail by \(16n^4\sum_{k\ge1}k^{-2}/M^2<32n^4/M^2\). The proof uses no dyadic-specific character identity; it applies to the chosen ternary modulus directly.

## All magnitudes and precision are paid in bits

The complete graph is a subset of the Cartesian product of nonzero signed integer operands after periodization. Consequently
\[
 0<A\le\left(2\sum_{a\ge1}a^{-4}\right)
           \left(2\sum_{b\ge1}b^{-2}\right)<8,
 \qquad 0<T_{M,n}<8M^6.                                    \tag{5}
\]
Thus the integer part of the raw trace has only \(O(\log n)\) bits, despite its large numerical scale. Compute a rational \(g\in(0,1)\) approximating \(\pi^6n^4/(2M^6)\) to absolute error at most \(1/(4096M^6)\). This needs \(O(\log n)\) accuracy bits. If \(|\widehat T-T_{M,n}|\le1/16\), then
\[
 |g\widehat T-B|
 \le g/16+|g-\pi^6n^4/(2M^6)|\,T_{M,n}
 <1/16+1/512.
\]
Together with (4), this is less than \(1/8\) from \(\sigma_2(n)\). Rounding \(g\widehat T\) to the nearest integer recovers the divisor sum exactly. One may equivalently ask for the trace of \({\cal R}/M^6\) to \(O(\log n)\) fractional bits; the constant absolute tolerance in (1) does not mean constant relative tolerance on its large raw value.

There are no denominator zeros on the admitted graph. For a nonzero grid label \(a\), \(|1-e^{2\pi ia/M}|\ge4/M\), using the least circular distance from zero and \(\sin(\pi t)\ge2t\) for \(0\le t\le1/2\). Thus the displayed denominator of \({\cal R}\) has modulus at least \(3(4/M)^6\). Its reciprocal gap costs only \(O(\log n)\) bits. Every individual graph value is acquired in polynomial bit work by modular inversion and elementary complex evaluation; the unresolved operation is their joint sum.

## The exact all-input target

For an arbitrary positive input \(N\), first remove its full power of three by repeated division, leaving \(n\) coprime to three. If \(n=1\), this already factors \(N\). Otherwise one reading (1) at the stated accuracy gives \(\sigma_2(n)\). The single-value divisor-sum reduction then gives the complete verified prime factorization of \(n\) in expected polynomial additional bit work, including repeated powers and all factor sizes. Reattach the removed power of three. [Bach, Miller and Shallit, Theorem 6 and §§4–5](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=7) · [Single-value receiver and full-powered-piece bookkeeping](one-linear-moment-of-symmetric-grades-and-factorization.md#the-single-value-factor-receiver-and-its-cost)

Therefore acquiring (1) in expected
\[
 \exp\!\bigl(O((\log n)^{1/4}(\log\log n)^{3/4})\bigr)
\]
work on every such input would attain the required classical all-input factorization target. This note proves the reduction, not the acquisition.

The kernel is a product of two one-coordinate rational functions. That separability does not separate their average through \(y_x=n/x\pmod M\). In the written denominator the frequency differences include \((1,0)\) and \((0,1)\); modulo any nontrivial quotient these cannot both be multiples of one common phase vector, since their determinant is one. The one-phase trace and interval sources therefore do not apply merely by rewriting this product. Computing the two marginal sums independently also does not determine (1). No general bivariate rational contractor, low-degree endpoint-profile representation, or all-input visibility promise is inferred.
