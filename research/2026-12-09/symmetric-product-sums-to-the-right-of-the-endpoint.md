# Symmetric product sums to the right of the endpoint

Let \(N\ge4\), \(L=\lfloor\log_2N\rfloor+1\), \(E=100NL\), and use all integer sites \(2\le x,y<N\) with \(xy\ge N\), counting both orientations. For rational \(t=1+\delta\) with \(0<\delta\le1/N\), put \(q=4xy-\delta(x-y)^2\). The symmetric generating function and its order-\(j\) derivative are
\[
 G(t)=(4N)^E\sum q^{-E},\qquad
 G^{(j)}(t)=(4N)^E(E)_j\sum (x-y)^{2j}q^{-(E+j)},\qquad j\ge0 .
\]
Every \(q>3N\). At each nondiagonal site this also implies \(t(x-y)^2/(x+y)^2<1\), so these parameters lie inside the original series' radius of convergence. Use \((E)_0=1\) and a zeroth-power mark equal to one. [Symmetric sum and its derivatives](summing-low-symmetric-product-jets-by-operand-sum.md)

## A short sum on the outer row

For any integer \(b\ge1\), if
\[
             \delta N^2\ \ge\ 100\left(1+\frac{b+j+5}{L}\right),       \tag{1}
\]
then \(G^{(j)}(1+\delta)\) can be computed with relative error \(2^{-b}\) in deterministic bit work polynomial in \(L,b,j\) and the encoding of \(\delta\). This charges the numerical derivative order. The proof applies to prime and composite inputs alike.

Enumerate directly for \(N<64\), and otherwise orient the pairs by \(x\le y\). Use the reference \(x=2,\ y_0=\lceil N/2\rceil,\ d_0=y_0-2\ge N/3\), with denominator \(q_0\). Then
\[
  q_0\le4N+4-\delta(N/2-2)^2\le5N .
\]
For \(x\ge3\) the derivative in \(y\) is \(4x-2\delta(y-x)\ge10\) on the ordered box and down to \(\max(x,N/x)\). If \(x\le\sqrt N\), evaluating there gives \(q\ge4N-\delta N^2/9\). For \(x\ge\sqrt N\), the value at \(y=x\) is already at least \(4N\). Thus for all \(x\ge3\),
\[
 q-q_0\ge\delta(5N^2/36-2N+4)-4
       \ge\delta N^2/10-4\ge\delta N^2/20 .
\]
The last inequality uses (1).

Set \(\Lambda=4(b+j+L+5)\) and \(\lambda=\Lambda/(E+j)\). If \(\lambda>1/2\), then \(N<E+j<2\Lambda\) and direct enumeration takes \(O(\Lambda^2)\) site tests. Otherwise put \(Q=q_0(1+2\lambda)\). For sites with \(q>Q\), their total contribution to the unscaled sum relative to the reference term is bounded by
\[
 N^2\,3^{2j}(1+2\lambda)^{-(E+j)}
 \le N^2\,3^{2j}e^{-\Lambda}<2^{-b-5}.
\]
Here \(|x-y|/d_0\le3\), including both orientations. Condition (1) gives \(\delta N(E+j)\ge2500\Lambda\), and \(Q-q_0\le10N\Lambda/(E+j)<\delta N^2/20\). Consequently every ordered site with \(q\le Q\) lies on \(x=2\).

On that row \(q-q_0\ge6(y-y_0)\) for \(y\ge y_0\). Evaluate all \(y\) from \(y_0\) to
\[
 \min\!\left(N-1,\,y_0+\left\lfloor\frac{q_0\Lambda}{3(E+j)}\right\rfloor\right)
\]
and double their sum. These sites are all off the diagonal. Retaining any extra sites with \(q>Q\) preserves the tail bound. The row uses \(O(1+N(b+j+L)/(E+j))\) evaluations. Compute each positive power term to relative error \(2^{-b-5}\) by rational logarithms and exponentiation in scientific notation. The common scale uses \(E\log(4N)+\sum_{i=0}^{j-1}\log(E+i)\). Guard bits for \(E+j\), the rational arguments and the number of summed terms give relative rounding error below \(2^{-b-3}\) and polynomial bit work. Zero marks in direct enumeration are detected exactly. No numerical iteration over \(N\) or \(E\) is needed on the short-row branch.

## A nearby scalar reading recovers a balanced prime pair

Instead take \(\delta=1/(100N^2)\), assume \(N=pr\) with distinct primes \(p<r\) and \(r/p\le2\), and set \(U=(r-p)^2/(4N)\le1/8\). The two true orientations contribute \(T=2(1-\delta U)^{-E}\). Every other site has \(xy\ge N+1\) and \(q\ge4N+3\). The remaining scalar mass satisfies
\[
    0\le G(1+\delta)-T\le N^2(1+3/(4N))^{-E}
       \le N^2 e^{-3E/(8N)} .
\]
Since \(T\ge2\), this yields relative contamination below \(1/(1000N^2)\). On \([0,1/8]\) the logarithm of the true contribution as a function of \(U\) has derivative \(E\delta/(1-\delta U)\ge L/N\). Consecutive candidates \(U=k/(4N)\) have log readings separated by at least \(L/(4N^2)\). A relative \(1/(100N^2)\) estimate of \(G(1+\delta)\) gives the true logarithm within \(1/(40N^2)\), including an additional \(1/(1000N^2)\) of log rounding. Monotone bisection with that precision determines \(k=(r-p)^2\). Integer square roots of \(k\) and \(4N+k\) give \(r-p\) and \(p+r\). All decoding and verification cost polynomial bit work. Acquiring this nearby scalar at the specified precision is a separate requirement from the short-row algorithm under (1). [Endpoint and left-side comparison](endpoint-precision-and-near-minimal-references-for-symmetric-product-sums.md)

## Ordinary relative accuracy throughout the right-hand interval

For \(0\le\delta\le1/N\) and \(0<\varepsilon\le1/2\), the unmarked \(G(1+\delta)\) has a deterministic fully polynomial relative approximation scheme on semiprimes, including prime squares and arbitrarily unbalanced pairs. On general composite inputs the algorithm uses one relative estimate of the divisor count \(\tau(N)\) to tolerance \(\varepsilon/32\). Conversely, a relative evaluator for the whole interval gives a relative evaluator for \(\tau(N)\) on composites. These are polynomial-cost reductions in \(L\), the written parameters and \(1/\varepsilon\).

If \(\varepsilon<N^{-10}\), enumerate the \(O(N^2)\) sites directly. This is polynomial in \(1/\varepsilon\). Otherwise take \(b=\lceil\log_2(16/\varepsilon)\rceil\) and use the short-row theorem at \(j=0\) whenever (1) holds. In the remaining range set
\[
 B=\max\{2,\lceil32E\delta N/\varepsilon\rceil\}.
\]
The failure of (1) bounds \(B=O((L+b)/\varepsilon)\), including \(B=2\) at the endpoint. On each row \(2\le x<\min(B,N)\), orient \(x\le y\) and start at \(y=\max(x,\lceil N/x\rceil)\). On \(y>x\) the denominator increases with derivative \(4x-2\delta(y-x)\ge6\), so the weights decrease. Group ranks starting at their largest weight. Use blocks of \(1+\lfloor\varepsilon s/32\rfloor\) values beginning at rank \(s\), truncated at the end, and use the first weight throughout. Only the last occupied block can overcount the size of any initial segment, by at most an \(\varepsilon/32\) fraction. Integrating this bound over levels gives the same multiplicative overestimate of the complete positive row. Use its off-diagonal sum twice and evaluate any legal diagonal exactly once to the requested numerical precision. The number of evaluations is \(O((1+L)/\varepsilon)\) per row. Division of \(N\) by each \(x\) gives the exact count \(D_{\rm small}\) of true sites covered, with their proper orientation multiplicities. [Monotone rank quadrature](canonical-power-tails-by-row-integration.md)

By symmetry it suffices to bound the weights on the remaining half-rows \(B\le x\le y\). They are
\[
 W(1-\delta U)^{-E},\qquad W=(N/(xy))^E,\quad
 U=(x-y)^2/(4xy)\le N/(4B).
\]
Thus \(E\delta U\le\varepsilon/128\) and \(1\le(1-\delta U)^{-E}\le e^{\varepsilon/64}\le1+\varepsilon/32\). The remaining true-site count is \(D=\tau(N)-2-D_{\rm small}\). The remaining false \(W\)-mass is at most \(N^2 e^{-50L}\), so replacing the entire remaining tilted mass by \(D\) incurs error at most \((\varepsilon/32)D+2N^2 e^{-50L}\). Since the input is composite, \(G(1+\delta)\ge\tau(N)-2\ge1\). Also \(2N^2e^{-50L}<\varepsilon/32\) when \(\varepsilon\ge N^{-10}\).

From the supplied estimate \(\widehat\tau\), use \(\widehat D=\max(0,\widehat\tau-2-D_{\rm small})\). Its absolute error is at most \(\varepsilon\tau(N)/32\le3\varepsilon G(1+\delta)/32\). Add it to the small-row estimates. Compute the small-row terms to relative tolerance \(\varepsilon/32\), then use guard bits for the number of terms to bound all positive-sum rounding by another relative \(\varepsilon/32\). Even including the rank quadrature, the small-row relative error is at most \((1+\varepsilon/32)^3-1<\varepsilon/8\). The preceding bounds allow another \(\varepsilon/32\) for the final addition and give total relative error below \(\varepsilon\). The row inventory and all numerical work are polynomial in \(L\), the parameter encodings and \(1/\varepsilon\). On the semiprime promise a square test gives \(\tau(N)=3\) for a prime square and \(4\) for a product of distinct primes.

For the converse, \(G(1)=\tau(N)-2+e\), with \(0\le e\le N^2e^{-50L}\). When \(\varepsilon\ge N^{-10}\), adding 2 to a relative-\(\varepsilon/4\) estimate of \(G(1)\) gives a relative-\(\varepsilon\) estimate of \(\tau(N)\). At smaller tolerances direct divisor enumeration fits the same work budget. The ordinary scheme's dependence on \(1/\varepsilon\) matters at the nearby factor receiver's tolerance \(1/(100N^2)\), where the work bound permits numerical powers of \(N\).
