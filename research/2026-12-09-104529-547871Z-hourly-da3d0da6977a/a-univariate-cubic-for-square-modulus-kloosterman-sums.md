# A univariate cubic for square-modulus Kloosterman sums

Write \(M=n^2\), \(e_m(y)=\exp(2\pi i y/m)\), and take \(a\) coprime to \(n\). For \((n,6)=1\), the single complete cubic sum
\[
 S_M(a)=\sum_{x\bmod M}e_M(P_a(x)),\qquad
 P_a(x)=a(3x-x^3)/2
\]
equals \(K_M(a)=\sum_{x\bmod M}^{*}e_M(x+(a/2)^2x^{-1})\). Division by two is modular. Thus the magnitude and one-bit factoring reductions for \(K_M\) apply to a sum over all residues with a fixed univariate polynomial shape. Remove all powers of two and three before using the reduction. Each autocorrelation at a supplied lag has a polynomial-bit exact evaluation. A signed long-window mean of \(K_M/n\) on a unit high-digit stride also has a deterministic polynomial-bit estimate, for every odd \(n>1\). [Magnitude reduction](factorization-from-magnitudes-of-square-modulus-kloosterman-sums.md) and [one-bit reduction](one-bit-square-modulus-kloosterman-comparisons-and-factorization.md)

## Stationary classes and fixed lags

For \(x=x_0+nj\), the high digit contributes \(e_n(jP'_a(x_0))\). Since \(P'_a(x)=3a(1-x^2)/2\), only \(x_0^2=1\bmod n\) survives when \((n,6)=1\). Each such class has a unique lift \(z^2=1\bmod M\), since \(2x_0\) is a unit modulo \(n\). The phase is constant in the class and \(P_a(z)=az\bmod M\). This gives
\[
 S_M(a)=n\sum_{z^2=1\ (M)}e_M(az)=K_M(a).
 \tag{1}
\]
For the second equality the derivative of \(x+(a/2)^2x^{-1}\) on units vanishes precisely at \(x_0^2=(a/2)^2\bmod n\). Its phase at the lift \(x=(a/2)z\) is \(az\). This second calculation works also when \(3\mid n\). The signed sums in (1) are real by pairing opposite residues.

Index the additive lags by \(2t\bmod M\) and set \(A_a(t)=\sum_x e_M(P_a(x+2t)-P_a(x))\). The difference polynomial gives
\[
 A_a(t)=e_M\big(a(3t-t^3)\big)G_M(-3at),
 \qquad G_M(c)=\sum_{x\bmod M}e_M(cx^2).
 \tag{2}
\]
Indeed its quadratic part after translation is \(-3at(x+t)^2\). Let \(g=(c,M)\), \(m=M/g\). For \(m=1\), \(G_M(c)=M\). Otherwise the odd quadratic Gauss evaluation is
\[
 G_M(c)=g\,\epsilon_m\left(\frac{c/g}{m}\right)\sqrt m,\qquad
 \epsilon_m=1\ \ (m=1\bmod4),\quad \epsilon_m=i\ \ (m=3\bmod4).
\]
The symbol is the Jacobi symbol. Grouping modulo \(m\) gives the factor \(g\). The coprime formula follows from the classical prime Gauss evaluation, the recurrence \(G_{p^e}(v)=pG_{p^{e-2}}(v)\) for unit \(v\), and quadratic reciprocity in the Chinese remainder product. For computation one needs only a gcd, the Jacobi symbol, a square root and a root of unity with specified exponent. This gives a compact exact expression and absolute error \(2^{-b}\) in \(\operatorname{poly}(\log n,b)\) bit operations. The identity \(\sum_{t\bmod M}A_a(t)=|S_M(a)|^2\) uses all lags, including \(t=0\).

If \((n,6)=1\) and \((t,n)=1\), then \(G_M(-3at)=n\), since \(M\) is an odd square. Consequently
\[
             \sum_{\substack{t\bmod M\\(t,n)=1}} A_a(t)=nK_M(2a).
 \tag{3}
\]
Here the sum means all unit residues modulo \(M\). The right side follows by applying (1) to \(2a\), since each nonunit low-digit class in its cubic sum vanishes. Thus the unit-lag aggregate itself retains a complete Kloosterman reading.

## Two families of lags with evaluable sums

Continue with \((n,6)=1\). For a supplied unit \(t_0\bmod n\) one has
\[
 A_a(t_0+nj)=n e_M\big(a(3t_0-t_0^3)\big)e_n\big(3a(1-t_0^2)j\big).
\]
A binary-length arithmetic progression in \(j\), even with a supplied additive-character weight in \(j\bmod n\), gives one geometric sum. Its denominator when nonzero has magnitude at least \(4/n\). Over the full unweighted class the value is zero unless \(t_0^2=1\bmod n\), when it is \(n^2 e_M(a(3t_0-t_0^3))\). Finding every surviving unit class would supply all the stationary residues.

There is also an exact sum over nonunit lags. For a supplied divisor \(d\mid n\), set \(h=n/d\). Then
\[
 \sum_{\substack{j\bmod n\\ (j,n)=d}} A_a(nj)= n^2\mu^2(h).
 \tag{4}
\]
In fact \(A_a(nj)=n\sum_{x\bmod n}e_n(3aj(1-x^2))\). Summing first in \(j\) gives \(nd\sum_{x\bmod h}c_h(1-x^2)\), using the Ramanujan sum \(c_h(v)=\sum_{u\bmod h}^{*}e_h(uv)\) and \((3a,h)=1\). The last sum is multiplicative in \(h\). At an odd prime \(p\) it equals \(2(p-1)-(p-2)=p\). At \(p^e\), \(e\ge2\), two roots modulo \(p^e\) contribute \(2\varphi(p^e)\), and the \(2p-2\) other lifts of roots modulo \(p^{e-1}\) contribute \(-(2p-2)p^{e-1}\). All other summands vanish. This proves (4), including \(h=1\). In particular on a promised squarefree input one can sum the entire \(d=1\) family at once for \(n^2\). On an unrestricted input the right side requires the squarefreeness bit for \(h\).

Cai, Chen, Lipton and Lu prove polynomial-time evaluation of any complete quadratic exponential sum, with the variable count, input coefficient length and binary modulus length charged. This applies directly to (2). Their cubic hardness result in Corollary 5.1 fixes a prime-power modulus and takes a variable input hypergraph whose hyperedges specify cubic monomials. In (1) the input instead varies the modulus and scalar coefficient of one univariate cubic. Neither result classifies the computational complexity of evaluating (1). [Cai, Chen, Lipton and Lu, Theorem 1.1 and Corollary 5.1](https://arxiv.org/pdf/1005.2632)

## Signed means on long high-digit windows

Let \(n>1\) be any odd integer, \(L=\lceil\log_2(2n)\rceil\), and \(a_0,u\) units modulo \(n\). Choose an integer representative for \(a_0\). For binary \(T\ge1\) and any \(j_0\), consider
\[
 F(j)=K_M(a_0+n(j_0+uj))/n,\qquad
 B_T=T^{-1}\sum_{j=0}^{T-1}F(j).
\]
There is a deterministic estimate of \(B_T\) with absolute error \(O(\sqrt n L^2/T)+2^{-b}\) in polynomial time in the written inputs and \(b\). No factor count is an input. This estimates the signed first power. A separate construction handles even powers for a product of two distinct primes. [Short frequency windows for even powers](short-frequency-windows-in-square-modulus-kloosterman-powers.md)

The stationary expression for \(K_M/n\) in (1) gives one frequency \(k=uz\bmod n\) for each root \(z^2=1\bmod M\). Equivalently \(k^2=u^2\bmod n\). Each coefficient has absolute value one and equals \(e_M((a_0+nj_0)z)\), with \(z\) the unique lift of \(ku^{-1}\bmod n\). Compute this lift by one linear congruence modulo \(n\). For a least signed representative with \(|k|\le\sqrt n\), the equation forces the integer equality \(k^2=[u^2]_n\), where brackets give the least nonnegative representative. Thus a single integer square test gives all retained terms, at most two. Each term in \(B_T\) uses the geometric mean \((1-e_n(Tk))/(T(1-e_n(k)))\). Its denominator before multiplication by \(T\) has magnitude at least \(4/n\), so polynomial precision in the input lengths and \(b\) gives total rounding error \(2^{-b}\).

For the tail, each interval of \(\lceil\sqrt n\rceil\) consecutive integers contains \(O(L)\) roots of \(k^2=u^2\bmod n\), uniformly in its center. Here is a lattice proof of the count. Bounded \(n\) can be handled directly. Cover a block by a fixed number of intervals \(|x|\le X=\lfloor\sqrt n/16\rfloor\) after integer translation \(k=c+x\). Put \(f(x)=(c+x)^2-u^2\) and \(s=4L\). Use the \(2s\) polynomials \(n^{s-i}x^j f(x)^i\) with \(0\le i<s\), \(j=0,1\), scaling the degree-\(\ell\) coefficient by \(X^\ell\). The coefficient lattice has triangular determinant \(n^{s(s+1)}X^{s(2s-1)}\). LLL gives a nonzero polynomial whose scaled coefficient vector has Euclidean norm at most
\[
       2^{(2s-1)/4}n^{(s+1)/2}X^{(2s-1)/2}< n^s/\sqrt{2s}.
\]
The inequality uses \(X\le\sqrt n/16\) and \(s=4L\). At a modular root in the interval the polynomial value is divisible by \(n^s\), and Cauchy–Schwarz bounds its absolute value strictly below \(n^s\). All those sites are ordinary integer zeros of a nonzero polynomial of degree at most \(2s-1\). This proves the count.

For \(|k|>\sqrt n\), the geometric mean has size at most \(n/(2T|k|)\). Summing this bound in successive \(\sqrt n\)-length blocks on each signed half gives \(O(\sqrt n L^2/T)\) from the root count and a harmonic sum. The algorithm computes only the retained terms. Choosing \(b=\lceil\log_2(2T)\rceil\) absorbs the numerical error in the same bound. A pointwise magnitude or threshold reading at one specified high digit would require further information.
