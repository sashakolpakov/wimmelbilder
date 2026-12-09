# Distinct fields with short norm-one fundamental units

Fix \(0<\alpha<1/4\) and \(5/6+2\alpha/3<\gamma\le1\). Suppose \(X^\gamma\le H\le X\), and set \(U=\lfloor X^\alpha\rfloor\), \(W=\sqrt{X+H}-\sqrt X\). Count positive fundamental discriminants \(D\in(X,X+H]\) whose maximal-order positive generator has norm \(+1\) and the form \((t+b\sqrt D)/2\) with \(t,b>0\) integral and \(b\le U\). This count is
\[
  \bigl(\alpha^2 K_++o_{\alpha,\gamma}(1)\bigr)W(\log X)^2,
  \qquad K_+=\frac14\prod_{p>2}\left(1-\frac3{p^2}+\frac2{p^3}\right)>0,
\tag{1}
\]
uniformly in \(H\). These fields have no norm-minus-one unit. The count uses the maximal-order unit group and includes both odd and even fundamental discriminants.

## Parity at two

Begin with positive \((t,b)\) satisfying \(t^2-Db^2=4\). For odd fundamental \(D\), \(D\equiv1\pmod4\) and \(t,b\) have the same parity. For odd \(t,b\) use \(x=t,u=b\) and count squarefree \(Q=(x^2-4)/u^2=D\) with \(x\) odd. Then \(Q\equiv5\pmod8\). For even \(t,b\), put \(t=2x,b=2u\), giving \(x^2-1=Du^2\). Writing \(u=2^s v\) with \(v\) odd, the condition \(D\equiv1\pmod4\) gives
\[
             x^2\equiv 1+2^{2s}\pmod{2^{2s+2}}.
\]
There is no solution at \(s=0\) or \(1\), since the required square is respectively \(2\bmod4\) or \(5\bmod16\). For \(s\ge2\) the class is \(1\bmod8\) and has four square roots modulo \(2^{2s+2}\).

For even fundamental \(D=4d\) with squarefree \(d\equiv2,3\pmod4\), \(t\) is even. Set \(x=t/2,u=b=2^s v\), so \(x^2-1=du^2\). For \(d\equiv2\pmod4\), \(s=0\) is impossible, and each \(s\ge1\) gives four roots of \(x^2\equiv1+2^{2s+1}\pmod{2^{2s+2}}\). For \(d\equiv3\pmod4\) and \(s=0\), \(x\) is even, giving two roots modulo four. The case \(s=1\) is impossible because it needs \(x^2\equiv13\pmod{16}\). For \(s\ge2\) there are four roots of \(x^2\equiv1+3\cdot2^{2s}\pmod{2^{2s+2}}\). The four-root count in each permitted higher-power case follows from the square map on odd units modulo \(2^j\), whose image for \(j\ge3\) consists of the residues \(1\bmod8\) and whose kernel has four elements.

These are disjoint cases of the following common problem. Count \(Q=(x^2-c)/u^2\) squarefree in an interval \((Y,Y+J]\), with \(c=1\) or \(4\), \(u=2^s v\), \(v\) odd. At the odd primes there are \(2^{\omega(v)}\) root classes modulo \(v^2\) for \(x^2=c\). The column headed weight gives the main interval length summed over the dyadic classes for each such odd root class.

| Case | \(Y,J\) | Denominator cap | Weight |
| --- | --- | --- | --- |
| \(D\) odd, odd \(b\) | \(X,H\) | \(v\le U\) | \(W/(2v)\) |
| \(D\) odd, even \(b\) | \(X,H\) | \(2^{s+1}v\le U\), \(s\ge2\) | \(W/(2^s v)\) |
| \(D=4d\), \(d\equiv2\pmod4\) | \(X/4,H/4\) | \(2^s v\le U\), \(s\ge1\) | \(W/(2^{s+1}v)\) |
| \(D=4d\), \(d\equiv3\pmod4\), \(s=0\) | \(X/4,H/4\) | \(v\le U\) | \(W/(4v)\) |
| \(D=4d\), \(d\equiv3\pmod4\), \(s\ge2\) | \(X/4,H/4\) | \(2^s v\le U\) | \(W/(2^{s+1}v)\) |

Indeed the real interval in \(x\) has length
\[
\sqrt{(Y+J)u^2+c}-\sqrt{Yu^2+c}=u(\sqrt{Y+J}-\sqrt Y)+O(1/(u\sqrt X)).
\]
The first row uses one parity class and period \(2u^2\). The other rows use period \(4u^2\), with two or four dyadic classes as above. The radical difference on the right is \(W\) in the first two rows and \(W/2\) in the other three. All rows exclude a square divisor at two by the imposed congruence on \(Q\).

## Uniform squarefree count

In each progression of step \(h=2u^2\) or \(4u^2\), write \(x=x_0+hn\). The integer quotient is a quadratic in \(n\). At an odd prime \(p\nmid v\), the substitution for \(x\) is invertible and \(x^2-c\) has two simple roots. Thus the quotient has two roots modulo \(p^2\). At \(p\mid v\), the leading coefficient \(h^2/u^2\) vanishes modulo \(p\), while \(2x_0h/u^2\) is a unit. There is one root modulo \(p\), lifting uniquely modulo \(p^2\), irrespective of the exponent in \(v\). For squarefree \(q\), the root count modulo \(q^2\) is at most \(\tau(q)\). The resulting odd-prime density is
\[
 S(v)=S_0\prod_{p\mid v}\frac{1-p^{-2}}{1-2p^{-2}},
 \qquad S_0=\prod_{p>2}(1-2p^{-2}).
\]

Choose \(0<\beta<1/2\) with \(\alpha+\beta<\gamma-1/2\) and \(1-2\beta<\gamma-1/2\), and put \(Z=\lfloor X^\beta\rfloor\). The interval for \(\beta\) is nonempty under the assumption on \(\gamma\). Truncate squarefree Möbius inversion at \(q\le Z\). The total number of original progressions is \(O(U\log(2U))\), because in each row at a given \(u\) there are at most four dyadic classes times \(2^{\omega(v)}\le\tau(u)\). Summing the rounding errors in the sieve through \(Z\) gives \(O(UZ\log(2U)\log(2Z))\). Extending the main series to infinity gives error \(O(W\log^2(2U)\log(2Z)/Z)\), by the reciprocal-square tail of \(\tau(q)\) and \(\sum_{u\le U}\tau(u)/u\ll\log^2(2U)\). The radical correction after dividing by the period contributes \(O(X^{-1/2})\), since \(\sum_u\tau(u)/u^3<\infty\).

For the omitted terms, a divisor \(q>Z\) with \(q^2\mid Q\) is odd. Write \(k=Q/q^2\) and \(w=uq\). Then \(x^2-kw^2=c\), with \(k=O(X/Z^2)\). For the large \(x\) under consideration, \(x^2-c\) is strictly between consecutive squares, so \(k\) is nonsquare. When \(c=1\), the elements \(x+w\sqrt k\) are norm-one units in the written order \(\mathbb Z[\sqrt k]\). For \(c=4\), \(x,w\) are odd and \(k\equiv1\pmod4\), giving norm-one units \((x+w\sqrt k)/2\) in \(\mathbb Z[(1+\sqrt k)/2]\). In either case the ratio of two increasing units is a norm-one unit greater than one in the same order. In the first order its coefficient of \(\sqrt k\) is a positive integer, so the ratio exceeds two. In the second its difference from its reciprocal is a positive integer multiple of \(\sqrt k\), with \(k\ge5\), giving the same conclusion. This remains valid when \(k\) is not squarefree. Since the units are \(O(U\sqrt X)\), there are \(O(\log X)\) of them per \(k\). Each has at most \(\tau(w)\ll_\epsilon X^\epsilon\) eligible factorizations \(w=uq\). The omitted incidence count is consequently \(O_\epsilon(XZ^{-2}X^\epsilon\log X)\).

The strict inequalities on \(\beta\), with small enough fixed \(\epsilon>0\), make all these errors \(o(W)\) uniformly in \(H\). The main term is the sum of the weights in the table times \(2^{\omega(v)}S(v)\). This argument bounds all omitted Möbius terms, with their multiplicities.

## Evaluation and fundamentality

Put \(g(v)=0\) for even \(v\), and \(g(v)=2^{\omega(v)}S(v)/S_0\) for odd \(v\). For each odd prime and every \(a\ge1\), \(g(p^a)=g(p)=2(1-p^{-2})/(1-2p^{-2})\). Its Dirichlet series for \(\Re s>1\) is \(\zeta(s)^2 E(s)\). The factors of \(E\), writing \(z=p^{-s}\), are \((1+(g(p)-1)z)(1-z)\) at odd primes and \((1-2^{-s})^2\) at two. The coefficient series for \(E\) converges absolutely for \(\Re s>1/2\), since \(g(p)-2=O(p^{-2})\). Write \(\kappa=E(1)>0\).

Convolve these coefficients with the divisor function. Its elementary hyperbola estimate \(\sum_{n\le T}\tau(n)=T\log T+O(T)\) gives \(\sum_{v\le T}g(v)=\kappa T\log T+O(T)\). Indeed the coefficient sums weighted by \(1/n\) and \(\log n/n\) converge absolutely, and the tail in the coefficient of \(T\log T\) is \(O_\sigma(T^\sigma\log T)=o(T)\) for fixed \(1/2<\sigma<1\). Partial summation yields
\[
                 \sum_{v\le T} \frac{g(v)}v
                    =\frac{\kappa}{2}(\log T)^2+O(\log(2T)).
\]
For the dyadic rows, replacing \((\log\lfloor U/2^{s+c'}\rfloor)^2\) by \((\log U)^2\) on the nonempty ranges costs \(O((s+c'+1)\log U)\) per term, with \(c'\in\{0,1\}\). The geometric weights sum these errors to \(O(\log U)\), and the omitted terminal weights are \(O(1/U)\). The aggregate row weights, after removing \(W/v\), are
\[
                  \frac12+\frac12+\frac12+\frac14+\frac14=2.
\]
This makes the leading coefficient \(\alpha^2 S_0\kappa\). At each odd prime, multiplication of the factor of \(S_0\) by that of \(E(1)\) gives \((1+2/p)(1-1/p)^2=1-3/p^2+2/p^3\). The factor at two is \(1/4\). This proves the expression for \(K_+\) in (1).

Finally each counted unit is a fundamental generator. If \(\lambda>1\) generates the maximal-order units modulo sign, then \(\lambda>\sqrt D/2\), using \(\lambda-\lambda^{-1}=b_0\sqrt D\) for norm \(+1\) or \(\lambda+\lambda^{-1}=b_0\sqrt D\) for norm \(-1\), with \(b_0\) an integer at least one. Any proper positive power of \(\lambda\) thus exceeds \(D/4\). The counted unit \(\varepsilon\) satisfies \(\varepsilon=b\sqrt D+\varepsilon^{-1}\le U\sqrt{X+H}+1<D/4\) for sufficiently large \(X\). Hence it equals \(\lambda\), and \(N(\lambda)=+1\). All units have norm \(+1\), since the remaining generator \(-1\) also has norm \(+1\). In particular a discriminant cannot be counted by two pairs in the table.

## Conditional sign in the short-unit population

The [short norm-minus-one count](short-negative-pell-field-count-2026-12-05.md) gives \((c_-+o(1))W\log X\) in the same interval and coefficient cap, with \(c_->0\) specified there. Thus among uniform distinct fields satisfying this cap, the fraction with norm-minus-one fundamental unit is
\[
                        \left(\frac{c_-}{\alpha^2 K_+}+o(1)\right)\frac1{\log X}.
\]
The logarithmic scales in (1) have classical precedents in Hooley's Pell counts over nonsquare radicands. The proof here keeps the fundamental-discriminant and coefficient conditions, the dyadic parity cases, and the short-interval uniformity explicit. [Hooley's theorem as stated by Fouvry, Theorem A](https://www.imo.universite-paris-saclay.fr/~etienne.fouvry/SizefundaPell.pdf#page=2)

The conditional sign count concerns this short-unit field population. It leaves open whether the original factoring source produces such fields with sufficient probability and whether the matching and saved-root conditions then hold jointly.
