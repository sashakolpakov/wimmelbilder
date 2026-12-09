# Factoring from narrow leading digits in a hidden prime base

Let \(n>1\) be odd and composite, \(L=\lceil\log_2(n+1)\rceil\), and \(1\le D\le n\) an integer. For \(p^a\parallel n\), write the two leading base-\(p\) digits of \(n\) as \(A,B\). Both positions exist since \(n\ge p\). Give a digit \(d\) width \(t(d)=1+\min(d,p-1-d)\). In \(O(D\operatorname{poly}(L))\) deterministic bit operations one can find a proper factor if any prime of \(n\) satisfies \(t(A)t(B)\le D\). The input consists only of \(n,D\). The method also succeeds when \(A\) is in the upper half and \(t(A)\le D\), independently of \(B\).

For \(C_u=\binom{2u}{u}\) put \(S_n=\{0<u<n:n\nmid C_u C_{n-u}\}\). On a miss, for every \(p\mid n\) there are at least \(D-1\) interior indices with \(p\nmid C_u C_{n-u}\). In particular the search splits \(n\) whenever even one such prime component has fewer than \(D-1\) indices. Here a split means one verified proper factor. Recursive use of this promise would require it on the resulting composite inputs as well. [Reflected product failures and the reduction from an individual index](factoring-from-failures-of-a-reflected-binomial-product.md)

## Recovering the base

Enumerate \(1\le e<L\), including the true \(e=\lfloor\log_p n\rfloor\). Write \(n=A p^e+v p^{e-1}\), where \(v=B+\theta\) and \(0\le\theta<1\). This holds at \(e=1\) with \(\theta=0\). Compute integer parts of roots of rational numbers by binary search on integer powers. Round search endpoints outward by at most two integers, clip to \([2,n-1]\), and verify divisibility for every candidate.

If \(A\ge(p-1)/2\), put \(t=p-A=t(A)\). Then
\[
    (1-t/p)p^{e+1}\le n<p^{e+1},\qquad
    0<p-n^{1/(e+1)}\le 3t/(e+1).
\]
Indeed \(1-t/p=A/p\ge1/3\), and on \([1/3,1]\) the derivative of \(x^{1/(e+1)}\) is at most \(3/(e+1)\). Search the one interval above this root for \(t\le D\).

For \(1\le A\le(p-1)/2\), enumerate \(1\le A<D\) and put \(U=\lfloor D/(A+1)\rfloor\). When \(t(B)\le U\), a low \(B\) gives \(v\le U\), and a high \(B\) gives \(p-v\le U\). In the first case
\[
             0\le(n/A)^{1/e}-p\le U/(eA).
\]
This follows from the derivative of \(x^{1/e}\) on \([1,\infty)\). In the second case
\[
             0< p-(n/(A+1))^{1/e}\le 2U/(e(A+1)).
\]
Here \(n/((A+1)p^e)\ge A/(A+1)\ge1/2\). Both bounds hold for every choice of the lower digits. Summing the interval lengths and rounding costs over \(A\) takes \(O(D)\) candidates per \(e\), since \(\sum_{A\ge1}1/(A(A+1))=1\). Exact power and division tests cost polynomial time in \(L\). Even on an incorrect guess every reported factor divides \(n\).

## Interior indices on a miss

Write \(n=p^a m\). Split each digit \(d_i\) of \(m\) in base \(p\) into two digits in \([0,(p-1)/2]\) summing to \(d_i\). There are exactly \(t(d_i)\) choices for the first digit, a consecutive integer interval. The resulting \(v,w\) satisfy \(v+w=m\), and doubling either has no carry. Thus \(u=p^a v\) gives \(p\nmid C_u C_{n-u}\). Distinct choices give distinct \(u\), and at most two are endpoints. The digits of \(n\) are those of \(m\) followed by \(a\) zeros of width one. Varying only the top two digits in the splitting of \(n\) gives an array of \(t(A)t(B)\) sites with strides \(p^e,p^{e-1}\). A trailing zero digit makes its side a singleton. This proves the claimed count. [Kummer's carry formula](https://www.cecm.sfu.ca/organics/papers/granville/paper/binomial/html/node3.html)

One can prescribe a residue class for these indices. Use \(D=(3K)^2\le n\) for a positive integer \(K\). On a miss one side of the array has length \(t>3K\). Fix the other split digits. For any supplied \(k\le K\) coprime to \(n\), the long side advances by a unit modulo \(k\), so every class contains at least \(\lfloor t/k\rfloor-2\ge1\) interior indices for each \(p\). The choice of class can depend on \(n\). Finding an individual index in that class still requires an additional operation.

## Searching a longer interval at a repeated prime

Given guesses \(s=e+1,\ 1\le a<s\), suppose \(p^a\mid n\) and \(p>n^{1/s}\). Put
\[
                  V=\left\lfloor n^{a/s^2}/32\right\rfloor .
\]
For any supplied integer center \(c\) of \(O(L)\) bits, a polynomial-size list of tested divisor candidates covers all such \(p\) in \([c-V,c+V]\), uniformly in \(a,s\). Compute \(V\) by integer comparisons. For \(V=0\) just test \(c\). The construction uses the integer LLL lattice for a monic linear small root, accounting for its multiplicity in the modulus. [Small roots modulo a divisor](https://arxiv.org/abs/1008.1284) [Explicit coefficient-lattice argument](translated-progressions-of-reflected-binomial-product-failures.md)

Take \(t=L+2,\ d=st\), and in degrees \(0\le j<d\) use the rows
\[
       n^{\max(0,t-\lfloor j/a\rfloor)}(X+c)^j .
\]
Substitute \(VX\) and use coefficient vectors. Each unscaled row at \(X=p-c\) is divisible by \(p^{at}\). Triangularity gives determinant \(n^{a t(t+1)/2}V^{d(d-1)/2}\). The first LLL vector gives a nonzero integer polynomial \(G\) after undoing the substitution. At \(|p-c|\le V\), Cauchy–Schwarz and the reduced-basis norm bound give
\[
 \frac{|G(p-c)|}{p^{at}}
 \le \sqrt d\,2^{(d-1)/4}\,32^{-(d-1)/2}
                       n^{a(s-1)/(2s^2)} <1 .
\]
For the strict inequality \(a<s,\ \log_2 n\le L,\ d\ge2(L+2)\) suffice, using \(\log_2 d\le d-1\). Hence \(G(p-c)=0\). List all integer roots by rational polynomial factorization, add \(c\), and test for proper divisors. The dimension is at most \(L(L+2)\), and coefficients, scaling, construction and reduction all have polynomial bit cost.

In the upper-leading case, one can therefore search all \(t(A)\le U\) using \(O(1+U/((e+1)(1+V)))\) tiles for the given \(a,e\), with singleton tests at \(V=0\). At a supplied low leading digit \(A\), the two intervals for \(t(B)\le U\) cost \(O(1+U/(e A(1+V)))\) tiles. Enumerating the valuation and length guesses adds a polynomial factor. The same tile method applies to a supplied rational leading proportion \(0<\gamma\le1\). If \(|A+v/p-\gamma p|\le U\le\gamma p/2\), then
\[
      |p-(n/\gamma)^{1/(e+1)}|\le 2U/((e+1)\gamma).
\]
This follows by taking the \((e+1)\)-st root of \(n/(\gamma p^{e+1})=(A+v/p)/(\gamma p)\). Charge the length of the interval in tiles and the bit length of \(\gamma\), clipping possible bases to \([2,n-1]\). The estimates price a supplied list of leading proportions. A covering list of subpower cost for every composite input is still missing.
