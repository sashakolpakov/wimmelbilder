# A public square containing a reflected binomial failure

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\). Write \(C_v=\binom{2v}{v}\) and \(S_n=\{0<u<n:n\nmid C_u C_{n-u}\}\). From \(n\) and a supplied bound \(R\), one can deterministically return a factor or construct one two-dimensional progression
\[
 \mathcal U=\{[4^{-1}(i+M j)]_n: |i|,|j|\le H\},\qquad
 H=O((1+\sqrt R)n^{1/4}).
\]
It has distinct addresses and contains a member of \(S_n\). Here \([\,]_n\) denotes the least nonnegative residue, and \(M\) is a multiple of four within four of \(\sqrt n\). At fixed \(R\) the construction takes polynomial bit time. An oracle deciding emptiness of \(S_n\) on subrectangles of this square suffices to find a factor in \(O(\log n)\) queries. Existence on the full square alone supplies no address. [How one failure yields a factor](factoring-from-failures-of-a-reflected-binomial-product.md)

## Precomputation and two small discriminants

Set \(B=n^{1/4}\), \(Y=\lceil B\rceil\), \(X=\lceil\sqrt{Rn}/Y\rceil\), \(H=100(X+Y+1)\), and \(M=4\lceil\sqrt n/4\rceil\). Use integer comparisons after clearing rational denominators. Assume \(B\ge 10^4(1+\sqrt R)\); otherwise trial division through \(\sqrt n\) costs \(O((1+R)\operatorname{poly}(\text{input bits}))\). If \(\gcd(M,n)>1\), it is already a proper factor. Put \(P\) equal to the nearest integer to \(n/M\), breaking ties arbitrarily. Since \(\sqrt n\le M<\sqrt n+4\), we have \(|M-P|\le9\). The threshold gives \(X<M\), \(2Y+2<p\), \(2H<M\) and \(2H(M+1)<n\), by \(p\ge B^2/\sqrt R\), \(Y\le B+1\), \(X\le\sqrt R B+1\). The last two bounds prove injectivity. Congruent addresses would imply the integer difference \(i-i'+M(j-j')\) vanishes, which forces \(i=i'\), \(j=j'\).

For \(m=1,2\), test the seventeen consecutive integers starting at \(\lceil2\sqrt{mn}\rceil\) for a square \(T^2-4mn\). When it is a square, test the two integer roots of \(z^2-Tz+mn=0\) for a proper gcd with \(n\). If \(|q-mp|\le2Y+2\), then \(T=q+mp\) is included because
\[
 0\le q+mp-2\sqrt{mn}
 =\frac{(q-mp)^2}{q+mp+2\sqrt{mn}}
 \le\frac{(2Y+2)^2}{4\sqrt n}<16 .
\]
One root would be \(q\). Thus after these tests both gaps \(|q-p|\) and \(|q-2p|\) exceed \(2Y+2\).

## A short relation and its reciprocal

The residues \(0,M,\ldots,YM\bmod q\) are distinct. Two consecutive residues in cyclic order are separated by a positive gap at most \(q/(Y+1)\). Subtraction and, if needed, reversing the sign give
\[
 qk=My+x,\qquad 1\le y\le Y,\quad 0<|x|\le X.
\]
Here \(k>0\) since \(M>X\), and \(k\le 2Y+1\) since \(M<2q\) and the chosen gap is less than \(q\). Divide \(k,y,x\) by \(\gcd(k,y)\), which divides \(x\). The bounds continue to hold, and either \(k\) or \(y\) is odd. The same relation gives
\[
 py=Pk+x',\qquad
 |x'|\le k/2+(p/M)|x|\le Y+1+X.
\]
This follows by substituting \(p y=(n/M)k-(p/M)x\). The unknown \(k,y,x\) are used only to prove existence.

For a prime \(r\mid n\), a multiple \(u=rv\) with \(0<v<n/r\) is in \(S_n\) whenever all digits of \(v\) and \(n/r-v\) in base \(r\) are at most \((r-1)/2\). Neither doubling then has a carry, even after shifting the digits by multiplication by \(r\), so \(r\nmid C_u C_{n-u}\). The reciprocal relation and parity choices below were developed in the joint research discussion.

- If \(q>2p\), use \(u=qk\). The integers \(k,p-k\) are positive and both less than \(q/2\).
- Suppose \(p<q<2p\) and \(k\) is odd. Use \(u=(n+qk)/2\). Its two multipliers at \(q\) are \((p+k)/2,(p-k)/2\). Both are positive and less than \(q/2\) by \(q-p>2Y+2\) and \(k\le2Y+1<p\).
- If \(p<q<3p/2\) and \(k\) is even, use \(u=py\). The multipliers \(y,q-y\) are positive. The latter is \(p+(q-p-y)\), where \(0<q-p-y<p/2\), and \(y<p/2\). Their base-\(p\) digits satisfy the criterion.
- If \(3p/2<q<2p\) and \(k\) is even, put \(t=2p-q\). Now \(2Y+2<t<p/2\), and \(y\) is odd. Choose \(c\in\{-1,1\}\) so \(q+c y\equiv0\bmod4\). Take \(v=(q+c y)/4\), \(u=pv\). Then
\[
 v=p/2-(t-c y)/4,\qquad q-v=3p/2-(3t+c y)/4.
\]
Both subtracted offsets are strictly between zero and \(p/2\) since \(y<t/2\). Thus \(0<v<p/2\) and \(p<q-v<3p/2\). The low digit of each multiplier is at most \((p-1)/2\), and their high digits are zero and one.

These cases exhaust the inputs since \(p\) is odd. In every case \(0<u<n\) and \(u\in S_n\).

## Placing all four witnesses in the same square

In the respective cases use these coefficients for \(4u\equiv i+Mj\bmod n\):
\[
\begin{array}{c|c|c}
u&i&j\\ \hline
qk &4x&4y\\
(n+qk)/2&2x&2y\\
py&4x'+4(P-M)k&4k\\
p(q+c y)/4&c(x'+(P-M)k)&c k
\end{array}
\]
All satisfy \(|j|\le8Y+4\), \(|i|\le4(X+Y+1)+36(2Y+1)\le H\). The modulus and both coordinate ranges of the square are fixed before the cases are distinguished.

To recover an address with a subrectangle emptiness oracle, bisect one coordinate range, test the first half, and keep an inhabited half. Then do the same in the second coordinate. One singleton remains; its physical index supplies a proper factor by gcd. For comparison, an actual row of this square can already be processed in polynomial time at fixed \(R\). After multiplying by four, its integer gcd contacts lie in a consecutive interval of length at most \(2H+1\). A translated monic linear lattice lists all contacts with either prime over \(O_R(1)\) tiles. Discard the zero residue, undo multiplication by four and test the original binomial failures after any split. The direct scan uses \(O_R(n^{1/4})\) rows. A faster way of selecting an inhabited row or jointly testing a subrectangle is still needed. [Translated linear contact tiles](translated-progressions-of-reflected-binomial-product-failures.md)
