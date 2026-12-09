# An all-precision bound for the complete reciprocal moment

Let \(N\ge3\) be odd, \(L=\operatorname{bitlen}N\), \(m=3L+6\), \(M=2^m\) and \(y_x=[Nx^{-1}]_M\) the positive canonical residue at an odd \(1\le x<M\). For \(b\ge1\) set \(\epsilon=2^{-b}\). The scalar
\[
 S=\sum_{x\ {\rm odd},\,1\le x<M}\frac1{x^3y_x}
\]
admits a deterministic relative-\(\epsilon\) approximation in
\[
 \epsilon^{-3/10-O(1/\log(b+2))}\operatorname{poly}(L,b)
\]
bit work, uniformly over \(N,b\). The exponent tends to \(3/10\) as \(b\) increases. At coarser precision \(\epsilon\ge4N/M\), the previous bound \(\epsilon^{-1/4}\operatorname{poly}(L,b)\) still applies. The refinement below concerns the false-product contribution at finer precision. [Smooth-factor approximation and the earlier cutoff](smooth-prime-factors-and-precision-of-the-reciprocal-moment.md)

## Bounding the remaining false addresses

Write \(Z=NS=D(N)+R\), where \(D(N)=\sum_{x\mid N}x^{-2}\). Each false address has \(xy_x=N+kM\) for \(1\le k<M\). Fix \(k\). Each such \(x\) is a distinct positive divisor of \(N+kM<M^2\). For any \(U\ge1\), the tail restricted to false \(x>U\) therefore satisfies
\[
 R_{>U}\le \frac{N}{MU^2}\sum_{1\le k<M}\frac{\tau(N+kM)}k
       \le \frac{N(m+1)D_M}{MU^2},
 \tag{1}
\]
where \(D_M\) bounds the divisor count of every integer up to \(M^2\). The first sum may include unused \(k\). Even its largest argument is below \(M^2\) since \(N<M\). Only the upper bound on their divisor counts enters the calculation.

For an explicit integer bound put \(h=\max(2,\lfloor\sqrt m\rfloor)\), \(t=\lfloor\log_2 h\rfloor\), and take
\[
 D_M=(2m+1)^h\,2^{\lceil2m/t\rceil}.
\]
In \(n=\prod p^{a_p}\le M^2\), each of the at most \(h\) primes up to \(h\) contributes at most \(2m+1\) to \(\tau(n)\). For the larger primes \(\sum a_p\le2m/t\), and \(a+1\le2^a\). Thus this \(D_M\) is valid and
\(\log_2 D_M=O(\sqrt m\log(m+2)+m/\log(m+2))=O(m/\log(m+2))\).
Integer square roots, bit lengths and powering construct the bound in polynomial bit work in \(m\).

Use the smooth-factor procedure at tolerance \(\epsilon/4\) to approximate the **true contribution** \(D(N)\) alone within \((\epsilon/4)Z\). Specifically extract the full powers of prime factors up to \(\lceil\sqrt{64L/\epsilon}\rceil\), with the usual square-root search cap, and compute the reciprocal divisor sum of the extracted part. Its Pollard–Strassen work is \(\epsilon^{-1/4}\operatorname{poly}(L,b)\). For the false contribution choose the smaller of \(M-1\) and
\[
 U_0=\left\lceil\sqrt{\frac{4N(m+1)D_M}{M\epsilon}}\right\rceil .
\]
Through this cutoff compute \(y_x\) by modular inversion, test \(xy_x\ne N\), and add \(N/(x^3y_x)\) only on a false word. The omitted mass is zero at the cap and at most \(\epsilon/4\) by (1) otherwise. Rounding each addition to absolute error at most \(\epsilon/[8(U_0+1)]\) costs polynomially many bits in \(m,b\) and adds at most \(\epsilon/8\) overall. Since \(Z\ge1\), the total error is below \(\epsilon Z\), also allowing a guard bit for final output rounding. Divide by \(N\) to obtain \(S\). The original, possibly smaller cutoff based on \(N/(MU)\) can also be used.

## A second algorithm for the whole graph

Put \(B=2^{\lceil m/2\rceil}\). Enumerate the \(B/2\) odd classes \(a\bmod B\). If \(x=a+Bz\), then \(B^2\equiv0\bmod M\) gives
\[
 y_x\equiv Na^{-1}-NB a^{-2}z\pmod M .
\]
Write \(y=y_0+sz+Mw\) using canonical coefficients \(y_0,s\) from this line. The integer coordinates \(z,w\) with \(1\le x,y\le M-1\) give precisely the required graph sites of this class, once each. These four affine inequalities define a bounded rational polygon of polynomial bit description. The two affine readings \(x,y\) are positive throughout it.

The fine-relative polygon summation theorem for real affine reciprocal powers evaluates the entire sum of \(x^{-3}y^{-1}\) on one such polygon to relative error \(\epsilon/4\) in \(\operatorname{poly}(m,b)\) bit work. All classes together cost \(O(\sqrt M\operatorname{poly}(m,b))\), including constructing their parameters. Positivity makes the sum of the per-class absolute errors at most \(\epsilon S/4\). Accumulating the approximations with absolute rounding error at most \(\epsilon/(8NB)\) per class is sufficient since \(S\ge1/N\). This algorithm directly evaluates both true and false contributions. [Fine-relative lattice polygon summation](fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md) · [Dyadic inverse graph on residue cells](polynomial-covers-of-a-dyadic-inverse-graph.md)

## Uniform precision dependence

Choose between the two algorithms by comparing their explicit address and class budgets, or interleave their deterministic computations until the first certified answer. Up to polynomial factors in \(L,b\), a bound on the resulting work is
\[
 \epsilon^{-1/4}
   +\min\left\{\sqrt M,\ 1+\epsilon^{-1/2}M^{-1/3+C/\log(m+2)}\right\}
\]
for an absolute \(C\). Indeed \(N=\Theta(M^{1/3})\), and the second expression inside the minimum bounds \(1+U_0\) by (1). To bound the minimum uniformly put \(X=1/\epsilon\). If \(M\le X^{3/5}\), the first expression is at most \(X^{3/10}\). Otherwise \(m>3b/5\), so \(C/\log(m+2)\le C'/\log(b+2)\). For sufficiently large \(b\) the exponent of \(M\) is negative, and substitution of the lower bound \(M>X^{3/5}\) gives \(1+X^{3/10+O(1/\log(b+2))}\). Bounded \(b\) also gives a uniform bound since the exponent is negative for all sufficiently large \(m\).

The exponent measures the cost of approximating this scalar uniformly over inputs. The separate two-prime recovery result uses the precision threshold proved in the smooth-factor note.
