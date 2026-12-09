# Full projected words at square-root replication

Let \(n>1\), \(L=\lceil\log_2(2n)\rceil\), \(c\) a written unit modulo \(n\), and \(k\ge1\) a binary integer. Put \(P_k(X)=\prod_{j=1}^k(X-j)\). Draw a uniform pair \((x,y)\bmod n\) satisfying
\[
                      (yP_k(x))^L=0\bmod n
\]
and form \(w=x+cy\bmod n\). Take \(b\ge1\) independent such pairs and condition on their \(b\) projected words being equal.

**Theorem.** For every prescribed \(k\) and \(1\le b\le\sqrt k\), the full common word has an exact sampler of expected bit cost polynomial in \(L,\log(2k)\). The input consists of \(n,c,k,b\). The result applies to repeated prime powers and also to even \(n\). For any fixed \(0<\gamma<1\) and \(b\le k^\gamma\), the same construction has expected bit cost
\[
    \bigl(1+n^{\max(0,\gamma-1/2)/2}\bigr)\operatorname{poly}_\gamma(L,\log(2k)).
\]
The law is normalized on the whole residue grid. The prescribed threshold and the number of records are fixed before the draw. [Saturated modular lines, including the random-threshold and two-point experiments](saturated-modular-lines-and-recorded-prime-thresholds.md)

## The density and its small prime components

For each \(p^e\parallel n\), the equation is equivalent to \(p\mid yP_k(x)\), since \(e\le L\). Given \(w\bmod p^e\), each allowed \(x\bmod p\) has \(p^{e-1}\) lifts, and \(y=c^{-1}(w-x)\) is determined by the chosen lift. If \(p\le k\), all \(p\) residues for \(x\) are allowed. If \(p>k\), the admissible set is the union of \(\{1,\ldots,k\}\) and \(\{w\bmod p\}\). Define
\[
 d(w)=\#\{p\mid n:p>k,\ [w]_p\in[1,k]\},\qquad
 t=\left(\frac{k}{k+1}\right)^b ,
\]
where \([w]_p\) is the least nonnegative residue. CRT multiplies the fiber sizes across distinct prime bases. Equality of \(b\) independent projections raises each fiber size to the power \(b\), so the required weight relative to the uniform grid, before normalization, is \(t^{d(w)}\). All higher prime-power digits are conditionally uniform. In particular \(k\ge n\) gives a uniform word immediately. Henceforth assume \(1\le k<n\). [Local fiber calculation](saturated-modular-lines-and-recorded-prime-thresholds.md#removing-the-higher-prime-power-digits)

First take \(b\le\sqrt k\). Find and remove the whole powers of the prime bases through \(4L^2\) by trial division, a polynomial bit cost. For each such \(p^e\), draw a uniform residue modulo \(p\) if \(p\le k\). Otherwise choose \([1,k]\) with probability \(kt/(p-k+kt)\) and its complement with the remaining probability. Draw uniformly in the selected set and lift uniformly modulo \(p^e\). Use independent draws across powers. The denominator is at least one. Binary powering at an argument in \([0,1]\) computes \(t\) to \(j\) absolute bits in polynomial work in \(j,\log(2k),\log(2b)\). For example, clipped arithmetic with \(O(j+\log(2b))\) fractional bits bounds the accumulated error in the power by \(2^{-j}\), by the product error inequality on \([0,1]\). Another \(O(L)\) guard bits suffice for the displayed quotient. Comparing successively refined enclosures with an independent uniform binary tape gives the exact interval choice with polynomial expected bit work.

Let \(N\) be the cofactor that remains. If \(N=1\) there is nothing more to draw. Otherwise propose \(w\) uniformly modulo \(N\) and retain it with probability \(t^{d_N(w)}\), where \(d_N\) uses only primes of \(N\). The mean acceptance is bounded below by an absolute constant. For \(k\ge L^2\) the pointwise acceptance is at least \(\exp(-Lb/k)\ge e^{-1}\). For \(k<L^2\), use \(1-t\le b/(k+1)\). At each \(p>k\) the local rejection has probability \((k/p)(1-t)\le b/p\), so the total mean acceptance is at least
\[
               1-\sum_{p\mid N,\ p>k} b/p\ \ge\ 1-Lb/(4L^2)\ \ge\ 3/4 .
\]
This bound permits arbitrarily many distinct prime bases within the input size.

## Charging the arithmetic to a public coin

On each uniform proposal, independently open a gate with the rational probability
\[
                       \theta=\min(1,Lb/k).
\]
If it stays closed, accept. On opening, determine \(d_N(w)\) by the procedure below and reject with probability \((1-t^{d_N(w)})/\theta\). This is at most one, by \(1-t^{d_N(w)}\le b d_N(w)/(k+1)\le Lb/k\). Thus the acceptance at every individual \(w\) is exactly \(t^{d_N(w)}\). Compute the power using exponent \(b d_N(w)\), with the zero exponent giving immediate acceptance. Since \(\theta^{-1}\le k\), the division and subtraction in the rejection coin require only \(O(\log(2k))\) extra absolute precision bits. Use a fresh lazy comparison for this coin.

If \(k^2\ge N\), factor \(N\) on the open gate by the factorial-block search through \(\lfloor\sqrt N\rfloor\) and test the qualifying bases directly. This costs \(O((1+N^{1/4})\operatorname{poly}(L))\). If \(k^2<N\), first find all prime bases through \(k\) by the same search at that bound, remove their entire powers from \(N\), and denote the result by \(N'\). These removed bases have constant local fibers. The searches cost \(O((1+\sqrt{k})\operatorname{poly}(L))\), including restarts to obtain every small prime. [All prime factors below a supplied bound](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

For \(N'>1\), compute the product \(P_k(w)\bmod N'\) in \(O((1+\sqrt k)\operatorname{poly}(L))\) bit work. With \(B=\lceil\sqrt k\rceil\), form \(Q(Z)=\prod_{i=1}^B(Z-i)\) by a product tree over \(\mathbb Z/N'\). Evaluate \(Q\) at \(w-sB\) for \(0\le s<\lfloor k/B\rfloor\) by a multipoint remainder tree. Multiply the evaluations and the remaining fewer than \(B\) individual factors. All polynomial divisions in the evaluation tree use monic divisors and are valid over the residue ring with zero divisors. Fast polynomial arithmetic at degree \(O(\sqrt k)\) gives the same bit bound as in the factorial-block search. This step uses \(O(\sqrt k)\) degree and evaluation sites even when the shifted blocks cross residue zero.

Let \(g=\gcd(P_k(w),N')\), or \(g=1\) when \(N'=1\). Every prime of \(N'\) exceeds \(k\), hence \(d_N(w)=\omega(g)\). Count the distinct prime divisors by testing each current remainder for primality and, when it is composite, finding its least prime factor \(p\) by the factorial-block search with a successively doubled bound. This costs \(O(\sqrt p\,\operatorname{poly}(L))\) per discovered base. Remove its entire power in the gcd. A final prime remainder contributes one at polynomial cost. Even a partial power of \(p\) in the gcd suffices to count its base.

The open gate is independent of \(w\). Under the resulting uniform proposal, a given \(p\mid N'\) divides \(g\) with probability exactly \(k/p\), since the \(k\) offsets are distinct modulo \(p\). Thus the conditional mean of the numerical search charges is at most
\[
             \sum_{p\mid N'}\sqrt p\,\frac{k}{p}
                   \ \le\ \omega(N')\sqrt k\ \le\ L\sqrt k .
\]
Together the two gate branches cost, including the opening probability, at most
\[
        \bigl(1+\theta\min(\sqrt k,N^{1/4})\bigr)
                          \operatorname{poly}(L,\log(2k),\log(2b))
\]
per proposal in expectation. For \(b\le\sqrt k\), \(\theta\sqrt k\le L\). The unconditional expected work per attempt divided by mean acceptance pays for all retries, including the attempts on which a large gcd was factored. Combine the accepted word and the independent small-component words by CRT. The result has exactly the common-word law.

For the general bound \(b\le k^\gamma\), remove bases through \(4L^{\lceil1/(1-\gamma)\rceil}\) instead. If \(k\ge L^{1/(1-\gamma)}\), the pointwise acceptance is again at least \(e^{-1}\). Otherwise \(Lb\le L^{1/(1-\gamma)}\), so the small-\(k\) acceptance bound still gives \(3/4\). In the work bound above use \(\theta\le L k^{\gamma-1}\) and \(N\le n\). For \(k\le\sqrt n\) the extra term is at most \(L k^{\gamma-1/2}\), and for \(k>\sqrt n\) it is at most \(L n^{1/4}k^{\gamma-1}\). These give the asserted exponent, including polynomial expected work at \(\gamma=1/2\).

The public correction gate, shifted block evaluation and uniform-proposal search bound were developed in the root discussion.
