# Numerical-order caches for chosen complex Gauss sums

The [Gaussian FFT source](chosen-complex-gauss-sums-by-a-gaussian-fft.md) constructs a reusable exact cache at each fixed character order. Its construction is also uniform when the **numerical order is charged**. This note makes that invoice explicit; the frozen fixed-order source is unchanged.

Supply a prime \(p\ge3\), an integer \(d\ge2\) dividing \(p-1\), and a nontrivial multiplicative character \(\chi\) of exact order \(d\), with its specified complex embedding. As in the source, certified evaluation of the character at precision \(t\) must have its actual polynomial cost in \(t+\log p\) and its description charged. Exact order and the chosen root-of-unity correspondence are part of the input contract; no discrete-logarithm oracle is supplied.

One can prepare an exact representation of
\[
                         G(\chi)=\sum_{x\bmod p}\chi(x)e_p(x)
\]
in \(\sqrt p\,\operatorname{poly}(d,\log p)\) bit work. Thereafter every requested absolute precision \(2^{-b}\) costs \(\operatorname{poly}(d,b,\log p)\), without another numerical \(\sqrt p\)-length transform. Polynomial factors also include the written character-description cost. The dependence is on \(d\), not on \(\log d\).

## Uniform coefficient and isolation bounds

Put \(D=d\varphi(d)\le d^2\) and \(H=2\sqrt p\). The exact polynomial from the source is
\[
 P(X)=\prod_{s\in(\mathbb Z/d\mathbb Z)^*}
                         (X^d-G(\chi^s)^d)\in\mathbb Z[X].       \tag{1}
\]
Its degree is \(D\), every root has absolute value \(\sqrt p\), and every coefficient has absolute value at most \(2^D p^{D/2}\). Integrality follows from cyclotomic Galois invariance exactly as in the source. The group of units modulo \(d\) can be listed in polynomial numerical \(d\)-work using gcds. Evaluating \(\chi^s\) uses certified exponentiation with \(s\le d\).

All coefficients of (1) can be rounded exactly from Gauss-sum approximations with
\[
                         O\bigl(d^2(\log p+\log(d+1))\bigr)      \tag{2}
\]
absolute fractional bits. Indeed, the error in a \(d\)-th power is bounded by its input error times \(d(2\sqrt p)^{d-1}\) when the input error is at most one. Forming at most \(d\) factors increases the total coefficient error by at most \(\exp(O(d^2(\log p+\log(d+1))))\). A fixed larger constant in (2) therefore makes every final coefficient error less than \(1/4\). Round real parts to integers, keeping the imaginary enclosures as a check.

There are at most \(d\) Gaussian transforms, each with precision polynomial in \(d,\log p\); their total cost is \(\sqrt p\,\operatorname{poly}(d,\log p)\). Polynomial multiplication and exact polynomial gcd have polynomial bit complexity in their degree and coefficient length. Thus the monic squarefree part
\[
                             P_0=P/\gcd(P,P')
\]
is obtained within the same bound. It is integral, of degree at most \(D\), and its coefficient height obeys the same root-based bound.

For distinct roots of \(P_0\), the integer-discriminant argument in the source gives the explicit separation
\[
                              \sigma=H^{-D^2}.                 \tag{3}
\]
A certified approximation to the chosen \(G(\chi)\) with error less than \(\sigma/16\) immediately specifies an isolating disk. It takes \(O(d^4\log p)\) bits. There is no enumeration of a planar subdivision or of all cyclotomic conjugates beyond (1).

To make subsequent refinement uniform as well, write \(\alpha=G(\chi)\) and \(m=\deg P_0\). Then
\[
 |P_0'(\alpha)|=\prod_{\beta\ne\alpha}|\alpha-\beta|
                 \ge \sigma^{m-1}\ge H^{-D^3}.                 \tag{4}
\]
On the disk \(|z-\alpha|\le1\), polynomial derivatives through order two are bounded above by \(\exp(O(D(\log p+\log(D+1))))\), directly from the coefficient bound. Consequently a further approximation with
\[
                         O\bigl(D^3(\log p+\log(D+1))\bigr)
                           =O\bigl(d^6(\log p+\log(d+1))\bigr) \tag{5}
\]
bits lies in a certified Newton neighborhood: the derivative stays bounded away from zero, and the usual quadratic error estimate follows from (4) and the second-derivative bound. The constant in (5) is chosen uniformly, not separately for each \(d\). This initialization is another Gaussian transform of polynomial precision and remains within the preparation invoice.

Starting there, rational complex Newton iteration with outward error bounds and doubling precision refines the root to \(b\) absolute bits in \(\operatorname{poly}(d,b,\log p)\) work. Each iteration evaluates one degree-\(D\) integer polynomial; guard bits are bounded by (5) plus the requested precision. The isolating disk fixes the actual additive embedding. Coincident descriptions among the factors of (1) are removed before refinement, so no false separation assumption is needed.

The exact cache consists of \(P_0\), the rational isolating disk, and the certified initial approximation. Its written size is polynomial in \(d,\log p\). This proof supplies a numerical-order bound even though the fixed-order source did not assert one.

## A charged growing pure-monomial degree

Supply an integer \(k\ge1\), with its numerical size included in the cost. At a named prime \(p\), set \(d=\gcd(k,p-1)\le k\). If \(d>1\), an exact order-\(d\) character can be built by the finite-field power and \(d\)-entry table in the source. Factoring \(d\) by trial division and testing the order cost polynomial in \(d,\log p\); random trials have success probability \(\varphi(d)/d\ge1/d\). No factorization of \(p-1\) is needed. This construction is expected polynomial; the cache for a supplied character is deterministic.

For every unit \(a\bmod p\),
\[
 \sum_{x\bmod p}e_p(a x^k)
       =\sum_{j=1}^{d-1}\chi(a)^{-j}G(\chi^j).                  \tag{6}
\]
For \(d=1\) the sum is zero. Cache each nonprincipal character in (6), using its actual order \(d/\gcd(d,j)\). There are fewer than \(k\) such caches. Preparation costs \(\sqrt p\,\operatorname{poly}(k,\log p)\), and all later coefficients and precisions cost \(\operatorname{poly}(k,b,\log p)\). The unit-slope average has absolute value at most \(2k/\sqrt p\).

Thus the selected-prime interval construction for an actual physical observation \(t^k\bmod M\) has pointwise interval scores \(O(kL/\sqrt p)\), where \(L\) is the input bit length. Starting complete searches at \((CkL)^2\) has polynomial numerical \(k,L\) cost. If completion first exposes a selected \(q\in(X,4X]\), the old unresolved strip has size \(O(kL/\sqrt X)\), which pays its \(\sqrt q\,\operatorname{poly}(k,L)\) cache. The cache is prepared once before the positive retry race; subsequent coins have polynomial cost. Other selected coordinates are sampled physically, exactly as in the fixed-degree transfer.

For any resource parameter \(Q\), when \(k=\exp(O(Q))\), polynomial numerical \(k\)-overhead is still \(\exp(O(Q))\). This observation does not create the requisite physical higher carry, an arbitrary mixed polynomial phase, an uncharged bank of all fine cells, or a factor-revealing normalization. It is a uniform local preparation and refinement operation, with its numerical order fully retained in the cost.
