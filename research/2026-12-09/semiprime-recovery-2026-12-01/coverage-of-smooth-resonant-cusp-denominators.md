# Coverage of smooth resonant cusp denominators

This is a census of one arithmetic source family. It allows arbitrary input-dependent selection of every member of that family. At the quarter-scale budgets below, the family occurs on a vanishing fraction of integers in a common band, and also on a vanishing fraction of a fixed balanced distinct-semiprime population. This neither bounds the success of a factoring algorithm nor identifies difficult factoring inputs. In particular, it does not change the positive selection contract of [the smooth-divisor dynamic program](../selecting-smooth-divisors-for-resonant-hard-cusp-rows.md).

## A common band and an exact finite bound

Let \(U\ge32\) be real, let \(q\) be the least power of two at least \(U\log_2 U\), and put
\[
 X=\sqrt{q/\log_2q}.
\]
Then
\[
 U\log_2U\le q<2U\log_2U,\qquad
 \sqrt{U/2}\le X\le\sqrt{2U}<U.                         \tag{1}
\]
For the first bound on \(X\), use \(\log_2q\le2\log_2U\), which follows from \(\log_2\log_2U+1\le\log_2U\). The other bound follows from \(\log_2q\ge\log_2U\). Also \(q>4U\), so \(2N-jq\ne0\) for \(U<N\le2U\) and every nonzero integer \(j\).

Take real \(B\ge2\), \(J,D\ge1\). Let \(\mathcal E\) be the set of integers \(N\) in this band for which there are a nonzero integer \(j\), \(|j|\le J\), and a positive odd integer \(c\) satisfying
\[
 X/D\le c\le X,\qquad P^+(c)\le B,\qquad c\mid 2N-jq.  \tag{2}
\]
Here \(P^+(1)=1\); including \(c=1\), when permitted by the interval, is intentional. Write
\(\Psi(X,B)=\#\{n\in\mathbb Z_{\ge1}:n\le X,\ P^+(n)\le B\}\).
Then the exact bound
\[
 \boxed{\quad
 |\mathcal E|\le4\lfloor J\rfloor D U\,\frac{\Psi(X,B)}X
 \quad}                                                        \tag{3}
\]
holds without a distribution theorem for smooth numbers or for primes in progressions.

Indeed, for fixed odd \(c\), multiplication by two is invertible modulo \(c\). Each signed \(j\) selects one residue class of \(N\) modulo \(c\). The number of integers of that class in the half-open band \((U,2U]\) is at most \(U/c+1\le2U/c\le2DU/X\), by \(c\le X<U\). There are \(2\lfloor J\rfloor\) signed choices of \(j\), and at most \(\Psi(X,B)\) choices of \(c\). Unioning them proves (3). Repeated witnesses only decrease the count. The congruence and this proof also cover both signs of \(2N-jq\).

Thus selecting \(j,c\), their factorizations, or a subset of witnesses after reading the entire input \(N\) does not evade (3): the union already contains every allowed choice. Additional conditions such as \((c,j)=1\), a narrower denominator interval, or a prescribed sign of a row can only shrink the family. Restricting the inputs to odd integers costs at most an absolute factor in the resulting fraction.

The same proof applies to any common dyadic \(q\asymp U\log_2U\), with constants depending only on the two comparison constants; then \(X\asymp\sqrt U\). A common finite menu of such \(q\)'s incurs its cardinality. In particular, all powers of two in a fixed-factor range \([aU\log_2U,bU\log_2U]\) form an \(O_{a,b}(1)\)-element menu, even if the choice from that menu depends on \(N\). This qualification does not grant an unrestricted input-dependent modulus.

## An elementary Rankin estimate in the required range

The following proof uses the classical Rankin inequality, credited to [Rankin's 1938 paper](https://doi.org/10.1112/jlms/s1-13.4.242) and displayed explicitly as equation (1.4) on printed page 265 of [Hildebrand–Tenenbaum, *On integers free of large prime factors*](https://tenenb.perso.math.cnrs.fr/PPP/Psi%2B.pdf#page=1). The needed estimate is derived here; no smooth-number asymptotic or heuristic probability is imported.

For any \(s>0\), positivity and unique factorization give
\[
 \Psi(X,B)\le X^s\sum_{P^+(n)\le B}n^{-s}
       =X^s\prod_{p\le B}(1-p^{-s})^{-1}.                    \tag{4}
\]
The sum converges because it is the product of finitely many geometric series. Suppose
\[
 u=\frac{\log X}{\log B}>1,\qquad
 \delta=\frac{\log u}{2\log B}\le\frac14,\qquad s=1-\delta.
\]
All logarithms from here on are natural. Since \(s\ge3/4\), we have \(p^{-s}<2/3\), and hence
\[
 \begin{split}
 \log\prod_{p\le B}(1-p^{-s})^{-1}
 &\le3\sum_{p\le B}p^{-s}
 \le3\sum_{n=2}^{\lfloor B\rfloor}n^{-1+\delta}\\
 &\le3\int_1^B t^{-1+\delta}\,dt
 \le\frac{3B^\delta}{\delta}
 =\frac{6\sqrt u\log B}{\log u}.
 \end{split}                                                \tag{5}
\]
Thus even replacing the primes in the Euler-product estimate by all integers gives
\[
 \boxed{\quad
 \frac{\Psi(X,B)}X
 \le\exp\!\left[-\frac12u\log u+
              \frac{6\sqrt u\log B}{\log u}\right].
 \quad}                                                       \tag{6}
\]
The finite conditions preceding (5) are explicit. When they fail, (3) and the trivial \(\Psi(X,B)\le\lfloor X\rfloor\) still hold; the asymptotic conclusion below is only asserted for sufficiently large \(U\).

## Quarter-scale budgets

Set
\[
 Q_U=(\log U)^{1/4}(\log\log U)^{3/4}.
\]
Fix constants \(C_B,C_J,C_D>0\), and suppose the original bounds obey
\(B_0\le e^{C_BQ_U}\), \(J\le e^{C_JQ_U}\), and \(D\le e^{C_DQ_U}\).
Enlarge the smoothness bound to \(B=e^{C_BQ_U}\); all \(B_0\)-smooth witnesses remain included. This enlargement is a counting device, not a sieve or a numerical computation of all primes up to \(B\). With this \(B\) and (1),
\[
 u\asymp\frac{(\log U)^{3/4}}{(\log\log U)^{3/4}},\qquad
 u\log u\asymp(\log U)^{3/4}(\log\log U)^{1/4}.              \tag{7}
\]
In particular \(u\to\infty\), \(\delta\to0\), and
\[
 \frac{\log B}{\sqrt u(\log u)^2}
 =O\!\left((\log U)^{-1/8}(\log\log U)^{-7/8}\right)=o(1).
                                                                    \tag{8}
\]
Equations (3) and (6) therefore imply
\[
 \frac{|\mathcal E|}{U}
 \le\exp\!\left[-\left(\frac12-o(1)\right)u\log u+O(Q_U)\right].
                                                                    \tag{9}
\]
All constants and the \(o(1)\) may depend on the fixed budget constants, not on choices made separately for each input. Since
\[
 \frac{u\log u}{Q_U}\asymp
       \sqrt{\frac{\log U}{\log\log U}}\longrightarrow\infty,
\]
for every fixed \(A>0\), the right side of (9) is \(o(e^{-AQ_U})\). Multiplication by any fixed power of \(\log U\), or by a common \(e^{O(Q_U)}\)-size list of families with the same uniform bounds and band scales, preserves this conclusion. Only the explicitly bounded union is meant.

## Balanced distinct semiprimes in the same band

Let \(\mathcal P_U\) consist of products \(N=pr\), where \(p,r\) are primes in the disjoint intervals
\[
 \sqrt U<p\le\frac{21}{20}\sqrt U,
 \qquad \frac{13}{10}\sqrt U<r\le\frac75\sqrt U.
\]
These are odd distinct prime pairs for sufficiently large \(U\); their products lie in \((U,2U]\), and \(r/p\in(26/21,7/5)\subset[6/5,2]\). Unique factorization makes the map \((p,r)\mapsto pr\) injective on these separated intervals.

Ordinary prime counts on fixed-ratio intervals give
\[
 |\mathcal P_U|\ge c_0\frac{U}{\log^2U}                     \tag{10}
\]
for all sufficiently large \(U\), with an absolute \(c_0>0\). For an explicit primary source, [Dusart, Theorem 6.9, equation (6.5), printed page 9](https://arxiv.org/pdf/1002.0442#page=9) bounds \(\pi(x)\) above and below by \(x/\log x\) times \(1+O(1/\log x)\). Subtraction at each pair of fixed-ratio endpoints proves (10). No prime count in a progression or in a shrinking relative interval is used.

Since \(\mathcal E\cap\mathcal P_U\subseteq\mathcal E\), (3) and (10) give
\[
 \frac{|\mathcal E\cap\mathcal P_U|}{|\mathcal P_U|}
 \le C JD\log^2U\,\frac{\Psi(X,B)}X
 \le\exp\!\left[-\left(\frac12-o(1)\right)u\log u+O(Q_U)\right].
                                                                    \tag{11}
\]
Thus the same vanishing statement holds within this balanced distinct-semiprime population. It also holds for any larger balanced population in the band that contains \(\mathcal P_U\), using its larger denominator and the same upper bound on all covered integers.

This census permits arbitrary selection within (2), but says nothing about success through another denominator family, other arithmetic information, incidental gcd exits, or a different use of the same source. It proves no factoring lower bound and makes no assertion that the uncovered inputs are hard to factor. The all-input quarter-scale factoring goal remains unachieved.
