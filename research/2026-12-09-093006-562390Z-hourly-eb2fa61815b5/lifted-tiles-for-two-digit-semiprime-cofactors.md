# Lifted divisor searches for two-digit semiprime cofactors

Let \(n=pq\) for distinct odd primes \(p<q<p^2\), so the larger prime has exactly two digits in base \(p\). Write \(q=ap+r\) with \(1\le a,r<p\), and put
\[
       t(d)=1+\min(d,p-1-d),\qquad T=t(a)t(r).
\]
Given \(n\) and a positive integer \(D\), there is a deterministic algorithm which finds a factor if \(T\le D\), in \(O((1+D^{2/3})\operatorname{poly}(\log n))\) bit operations after reading \(D\). It requires neither digit. One can cap \(D\) at \(n\) because \(T<p^2<n\). The algorithm verifies each split by gcd. If it reports no split, its conclusion \(T>D\) uses the two-digit promise.

Choose the signed low digit \(e=r\) when \(r\le(p-1)/2\), and \(e=r-p\) otherwise. Then \(0<|e|\le t(r)\) and \(q=a'p+e\), where \(a'=a\) or \(a+1\). It follows that
\[
                       n-ep=a'p^2,\qquad \gcd(n-ep,n)=p.                 \tag{1}
\]
Indeed \(1\le a'\le p<q\). We use (1) on a whole interval of possible offsets \(ep\).

## High leading digit and small leading labels

If \(a>(p-1)/2\) and \(T\le D\), then \(p-a=t(a)\le D\). Since \(0<p^3-n<(p-a)p^2\), one has \(0<p-n^{1/3}<D\). Search the single integer interval from \(\lfloor n^{1/3}\rfloor\) through \(\lceil n^{1/3}\rceil+D\).

For the lower leading digit take \(K=\lceil D^{2/3}\rceil\). Test all \(1\le a\le K\). This loop can be capped at \(n^{1/3}\) since \(n>a^3\) for the true \(a\). At a correct label \(a\le(p-1)/2\), \(t(a)=a+1\). In the positive-\(e\) case,
\[
       0\le\sqrt{n/a}-p=\frac{ep}{a(\sqrt{n/a}+p)}
                  \le \frac{D}{2a(a+1)}.
\]
For negative \(e\), \(0\le p-\sqrt{n/(a+1)}=|e|p/((a+1)(p+\sqrt{n/(a+1)}))\le D/(a+1)^2\). Test both centers, rounding within one and allowing radius \(2+\lceil D/(a(a+1))\rceil\). Integer root comparisons suffice for all interval endpoints.

Intersect each test interval with \([2,\lfloor\sqrt n\rfloor]\). A block of \(W\) consecutive candidates admits a divisor search in \(O((1+\sqrt W)\operatorname{poly}(\log n))\) bit operations. Use blocks of length \(\lceil\sqrt W\rceil\), evaluate the product of that many consecutive monic linear factors at all block starts by a polynomial remainder tree, and multiply the final partial block directly. A nontrivial gcd can be refined by subdivision. Every tested integer is strictly below \(n\). Summing the costs of the two-center tests gives \(O((K+\sqrt D\log(2D))\operatorname{poly}(\log n))\). The high-leading branch costs \(O((1+\sqrt D)\operatorname{poly}(\log n))\). [Factorial-block divisor search](sampling-product-congruences-by-prime-size.md)

## A lifted search across the large leading labels

Use dyadic integers \(A\) with \(K/2\le A\le \min(D,\sqrt[3]n)\). If the leading digit is low and \(a>K\), some such band has \(A\le a<2A\). For that band,
\[
     q/p<2A,\qquad p\le\sqrt{n/A},\qquad
     |e|p\le (D/A)\sqrt{n/A}.
\]
By (1), the public interval about \(n\) of this last radius contains a multiple of \(p^2\). Round its endpoints outwards and intersect with \([1,2n-1]\), since \(0<|e|p<n\).

Search for multiples of the unknown divisor \(p^2\) of the *known modulus* \(N=n^2\). Its complementary divisor \(q^2\) is at most \((2A)^2p^2\). The linear approximate-divisor lattice lists every such multiple in a tile of integer radius \(V=\lfloor\sqrt n/(64 A)\rfloor\) around an arbitrary integer center. Specifically, take the balance bound \(R'=(2A)^2\) in the standard monic tile of radius \(\lfloor N^{1/4}/(32\sqrt{R'})\rfloor\). The divisibility argument only uses that the unknown integer divides \(N\) and is at least \(\sqrt{N/R'}\), so it applies to \(p^2\). The LLL basis and polynomial-root verification cost polynomial bit work in \(\log n\). For large \(n\), all tested \(A\le n^{1/3}\) give \(V\gg\sqrt n/A\). Bounded small inputs permit trial division. [Tile basis, determinant and root proof](translated-progressions-of-reflected-binomial-product-failures.md)

For each listed candidate \(v\), take \(\gcd(v,n)\) and retain only proper factors. In particular the center \(v=n\) cannot cause a false success. The genuine candidate in (1) gives \(p\). The number of tiles per band is \(O(1+D/\sqrt A)\). The dyadic sum costs \(O((\log(2n)+D/\sqrt K)\operatorname{poly}(\log n))\). Together the searches give the asserted \(D^{2/3}\) bound, also for large \(D\).

For the reflected binomial product, a negative search on this promise gives more than \(D-2\) distinct interior failures at \(p\). The indices are \(u=pv\) where both \(v,q-v\) are digit-low in base \(p\). The digits of \(q\) split without carries in exactly \(t(a)t(r)\) ways, of which at most two give endpoints. Their addresses remain unknown. [Failure components and the digit counts](factoring-from-failures-of-a-reflected-binomial-product.md)

## Lifting from supplied low digits for any cofactor length

For this operation the cofactor \(q\) may have any number of digits. Suppose a polynomial \(Q(X)\in\mathbb Z[X]\) supplies \(k\ge1\) low digits in the precise sense \(q\equiv Q(p)\pmod{p^k}\). Signed coefficients are allowed. Test \(c=Q(0)\) by gcd with \(n\). A proper gcd gives a split, and a gcd of \(n\) contradicts the supplied congruence because \(p\nmid q\). Thus \(c\) is a unit modulo \(N=n^{k+1}\).

In \((\mathbb Z/N)[X]/(X^{k+1})\) construct the inverse for composition of \(XQ(X)\) at zero. Write it as \(H(Y)=\sum_{j=1}^k h_jY^j\). In the equation \(H(XQ(X))=X\bmod X^{k+1}\), the new contribution at degree \(j\) is \(c^jh_j\), so comparison of coefficients computes each \(h_j\) by unit division. Put \(C=H(n)\bmod N\). Now \(pQ(p)\equiv n\bmod p^{k+1}\). Evaluating the composition identity at \(p\) gives
\[
                              p\equiv C\pmod{p^{k+1}} .
\]
For a single supplied signed low digit \(e\), this reduces to \(C=ne^{-1}\bmod n^2\). All steps cost polynomial work in numerical \(k\), \(\log n\), and the written coefficient data.

For example, suppose \(p\ge n^\beta\) for a public rational \(0<\beta\le1\) and we want to test \(p\) near a supplied center \(b\). The monic polynomial \(X+b-C\) now vanishes at \(p-b\) modulo \(p^{k+1}\), a divisor of \(N\) at least \(N^\beta\). A single lattice tile permits radius a constant times \(N^{\beta^2}=n^{(k+1)\beta^2}\). To check the constants, let \(t=\operatorname{bitlen}(N)+4\), \(d=\lceil t/\beta\rceil\), \(f=X+b-C\). Use rows \(N^{t-i}f^i\) for \(0\le i<t\), followed by \(X^j f^t\) for \(0\le j<d-t\), with columns scaled by \(V^i\). Their determinant is \(N^{t(t+1)/2}V^{d(d-1)/2}\). At a root of size at most \(V\le N^{\beta^2}/32\), the value of the polynomial from the first LLL vector is divisible by \(p^{(k+1)t}\) and has absolute value strictly smaller than this divisor. Indeed their ratio is at most
\[
 \sqrt d\,2^{(d-1)/4}\,32^{-(d-1)/2}
 N^{(t-\beta d)^2/(2d)+t/(2d)-\beta^2/2}<1,
\]
using \(|t-\beta d|<1\) and \(d\ge t\). Hence the true offset is among the polynomial's integer roots, and testing \(\gcd(b+X,n)\) verifies any proposed split. A safe power-of-two \(V\) of the stated order can be obtained by rounding down \(\beta^2\lfloor\log_2 N\rfloor\) and subtracting five from the exponent. Below radius one, test the individual center. Work is polynomial also in \(1/\beta\) and the input lengths. This precision uses the supplied local congruence. Taking a power of a linear polynomial with no further digit information does not furnish that congruence.

## A fixed number of cofactor digits

Suppose \(p^h\le q<p^{h+1}\) for a specified \(h\ge1\). Write \(s=h+1\), write the ordinary digits of \(q\) as \(q_i\), and now use the full width product \(T=\prod_{i=0}^h t(q_i)\). If \(T\le D\), the following deterministic search finds a factor in \(O_h((1+D^{(h+1)/(2h+1)})\operatorname{poly}_h(\log n))\) bit operations for fixed \(h\), after reading \(D\). The actual lower-digit enumeration is given below. The cap \(D\le n\) is valid because each admissible digit split gives a distinct integer between zero and \(q\), hence \(T\le q+1<n\).

Let \(a=q_h\) and \(K=\lceil D^{s/(2s-1)}\rceil\). In the upper-half leading case, \(0<p^{s+1}-n<(p-a)p^s\) shows that \(p\) is within \(D\) of \(n^{1/(s+1)}\). For each lower-half label \(1\le a\le K\), write \(n=a p^s+v p^{s-1}\), where \(q_{h-1}\le v<q_{h-1}+1\). The next width is at most \(U=D/(a+1)\), so either \(v\le U\) or \(p-v\le U\). Factoring the difference of two positive \(s\)-th powers shows that \(p\) is within \(U/a\) of \((n/a)^{1/s}\) or within \(U/(a+1)\) of \((n/(a+1))^{1/s}\), respectively. In each case the difference quotient is at least \(p^{s-1}\). Integer comparisons give rounded centers, and the same factorial-block tests cost \(O((K+\sqrt D\log(2D))\operatorname{poly}(s,\log n))\).

For the remaining lower-half labels use bands \(A\le a<2A\) with \(K/2\le A\le\min(D,n^{1/(s+1)})\), with \(A\) a power of two. In the correct band the \(h\) lower widths have product at most \(Z=D/A\). Enumerate all positive integer tuples \((v_0,\ldots,v_{h-1})\) with this product bound and both possible directions at each digit. For each resulting choice put
\[
       Q(X)=\sum_{i=0}^{h-1}X^i b_i(X),\qquad
       b_i(X)\in\{v_i-1,\ X-v_i\}.
\]
The true choice gives \(q\equiv Q(p)\bmod p^h\), including any carry from a high signed digit. The number of tuples with directions is at most
\[
                   2^h Z(1+\log Z)^{h-1}.
\]
Indeed, after choosing the first \(h-1\) widths, the number of final widths is at most \(Z\) divided by their product. Summing with the harmonic bound proves the estimate. Recursive loops bounded by the remaining product enumerate them with polynomial overhead in \(h,\log n\) per tuple. Apply the preceding constant-coefficient gcd guard and inverse-series calculation for each choice to get \(C\bmod N\), \(N=n^s\). For the true labels \(p\equiv C\bmod p^s\).

In this band \(p^s\ge n/(2A)\) and \(p\le(n/A)^{1/s}\). Search the whole latter range using the monic polynomial \(X+b-C\) at successive tile centers \(b\). A radius
\[
                V=\left\lfloor\frac{n^{1/s}}{32(2A)^{2/s}}\right\rfloor
\]
works. In the preceding determinant proof use \(t=2\operatorname{bitlen}(N)+4,\ d=st\) and the lower divisor bound \(n/(2A)\). The norm-to-divisibility ratio is bounded by
\[
          \sqrt d\,2^{(d-1)/4}32^{-(d-1)/2}
                   n^{(s-1)/(2s)}(2A)^{1/s}<1 .
\]
Here \(A\le n^{1/(s+1)}\) and \(s\ge2\), so the chosen \(t\) absorbs both remaining factors. As before, test integer roots by gcd. The number of tiles is \(O(1+A^{1/s})\), since the search length divided by the radius before flooring is \(32\cdot4^{1/s}A^{1/s}\). This bound also holds if that radius is below two, by testing single integers. All lattice dimensions and coefficient bit lengths are polynomial in \(h,\log n\).

Summing the large-label work over dyadic \(A\) costs at most
\[
       O\!\left(2^h(1+\log D)^{h-1}
               \frac{D}{K^{1-1/s}}\operatorname{poly}(h,\log n)\right).
\]
The geometric series converges uniformly since \(1-1/s\ge1/2\). Balancing with the \(K\) small-label cost gives the stated exponent. For varying \(h\), the displayed digit-enumeration factor remains part of the cost. On the specified digit-length promise, a negative search certifies more than \(D-2\) distinct interior reflected product failures at \(p\) by the same independent digit splits as above.
