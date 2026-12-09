# First descent from preselected binary norm forms

Let \(n=\log N\), \(Q=n^{1/4}(\log n)^{3/4}\), and \(R=n^{3/4}(\log n)^{1/4}\). A fresh uniform square modulo a fixed odd semiprime rarely has a short rational reconstruction supported on a preselected bank admitting \(\exp(o(R))\) primes. This applies to a binary-form first descent even if it can use every small-norm row, including those at large height near a real root.

## How many starts a bank can serve

Let \(N=pq\) with distinct odd primes and \(w\) be uniform in the group \(\operatorname{QR}_N\) of unit squares. Fix a prime set \(\mathcal P\) before sampling \(w\). A start is served if \(w=u/v\pmod N\) for nonzero integers \(u,v\) coprime to \(N\), with \(\max(|u|,|v|)\le X\) and all prime factors of \(|uv|\) in \(\mathcal P\). For \(Y\ge2\),
\[
 \Pr(\text{served})\le
 \frac{4\Psi(X,Y)^2+8X^2\displaystyle\sum_{r\in\mathcal P,\ r>Y}1/r}
 {|\operatorname{QR}_N|}.
 \tag{1}
\]
Here \(\Psi\) counts positive smooth integers. There are at most \(4\Psi(X,Y)^2\) signed pairs with both coordinates smooth. Otherwise some \(r>Y\) in the set divides a coordinate. There are at most \(2\lfloor X/r\rfloor\) signed choices for that coordinate, at most \(2\lfloor X\rfloor\) for the other, and two orders. Each pair produces at most one square. Also \(|\operatorname{QR}_N|=(p-1)(q-1)/4\ge N/9\).

Suppose \(X\le X_0=\sqrt N\exp(CQ)\) for fixed \(C\ge0\) and \(\log(2+|\mathcal P|)=o(R)\). Set \(Y=\lfloor\exp(cR)\rfloor\) for any fixed \(c>0\), put \(u_0=\log X_0/\log Y\), and use monotonicity in \(X\). Rankin's inequality gives
\[
 \Psi(X_0,Y)\le X_0^{1-\eta}\prod_{r\le Y,\ r\text{ prime}}(1-r^{-1+\eta})^{-1},
 \qquad \eta=\frac{\log u_0}{\log Y}.
\]
For large \(N\), \(1-\eta\ge3/4\). The logarithm of the Euler product is at most \(O(1)+\sum_{r\le Y}r^{-1+\eta}\) over primes. Partial summation using \(\pi(t)\ll t/\log t\) gives \(O(1+u_0/\log Y+\int_{\log 2}^{\log Y}\exp(\eta s)\,ds/s)\). In that integral use \((\exp(\eta s)-1)/s\le\eta\exp(\eta s)\) to obtain \(O(\log\log Y+u_0)=o(Q)\). Since \(2u_0\log u_0=(1/(4c)+o(1))Q\), the smooth term in (1) is at most \(\exp((2C-1/(4c)+o(1))Q)\). The other term is at most \(\exp(-(c+o(1))R)\). Taking \(c\) small enough for any fixed constant in the exponent gives \(\exp(-\omega(Q))\). If the probability is at least \(\exp(-KQ)\) for fixed \(K\), taking \(1/(4c)>2C+K+1\) forces \(\log(2+|\mathcal P|)\ge(c-o(1))R\).

This applies conditionally on any history that fixes the bank and leaves the next square uniform. If a controller starts an expected \(T\) draws, sum the conditional service bounds over the starts, each charged before its fresh randomness. For \(T=\exp(O(Q))\) the chance of ever serving a draw is still \(\exp(-\omega(Q))\), provided the per-draw estimate holds uniformly over histories. One can choose from a preselected family of banks after seeing \(w\) if its full prime union satisfies the same bound.

## How many primitive rows have small binary norm

Let \(F(A,B)=B^d f(A/B)\) for an integral squarefree polynomial \(f\) of degree \(d\ge8\) with nonzero constant term. Write \(\mathcal M=|f_d|\prod_i\max(1,|\alpha_i|)\) for the Mahler measure, where the \(\alpha_i\) are the roots. For \(U,V\ge1\), the number of primitive signed pairs of height at most \(U\) with \(|F(a,b)|\le V\) is bounded by
\[
 O\left(\exp\left(O\left(1+\frac{\log\mathcal M+\log V}{d}\right)\right)+d(1+\log U)\right).
 \tag{2}
\]
The constants are absolute.

Use dyadic shells \(H\le\max(|a|,|b|)<2H\). First take \(H\le |b|<2H\) and put \(x=a/b\). If \(k\) roots lie within \(H^{-1/2}\) of \(x\), their pairwise distances are at most \(2H^{-1/2}\). For any root pair use the upper bound \(2\max(1,|\alpha_i|)\max(1,|\alpha_j|)\), improving by \(H^{-1/2}\) for each of the close pairs. The discriminant is a nonzero integer, so
\[
 1\le |\operatorname{disc}(f)|\le 2^{d(d-1)}\mathcal M^{2d-2}H^{-k(k-1)/2}.
\]
It follows that \(k\le d/4\) if \(\log H\ge512(1+(\log\mathcal M+\log V)/d)\). Indeed \(k>d/4\) would give \(k(k-1)\ge d^2/32\) and make the right-hand side less than one.

If every root is at distance at least \(1/(16H^2)\) from \(x\), multiply the bounds by \(|f_d b^d|\ge H^d\) to get
\[
 |F(a,b)|\ge16^{-k}H^{d/2-3k/2}\ge16^{-d}H^{d/8}>V
\]
under the same height condition. Every admissible quotient must therefore be within \(1/(16H^2)\) of a root. Distinct reduced quotients with denominators of magnitude less than \(2H\) are separated by more than \(1/(4H^2)\). Each root covers at most one quotient, with at most two signed primitive representations. For \(|a|>|b|\) apply the same bound after swapping the coordinates, since the reciprocal polynomial is squarefree of degree \(d\) with the same Mahler measure. Each large shell thus contributes at most \(4d\) pairs. Counting all pairs below the shell threshold proves (2).

## Application to a rational special-prime step

Suppose a near-\(\sqrt N\) reconstruction can use any prime in a base of size \(\exp(O(Q))\). For each prime outside the base, require it to divide some nonzero rational-side value \(g_1a-g_0b\) at an admissible primitive row of a form in a preselected bank. Use squarefree forms as in (2) and suppose the number of form-slope pairs is \(\exp(O(Q))\), the coordinates of the slopes have absolute value at most \(G\ge1\), and uniformly
\[
 (\log\mathcal M+\log V)/d=o(R),\qquad
 \log(2+d)+\log\log(3+GU)=o(R).
\]
By (2) there are \(\exp(o(R))\) rows in the bank. Each nonzero value contributes at most \(\log(2GU)/\log 2\) distinct primes, so the total prime union also has size \(\exp(o(R))\). Equation (1) applies without listing the rows or assuming a smoothness law for their values.

This studies the rational special-prime first step with the displayed bounds imposed at the quarter scale. The Cogentic preprint uses a uniform masked square and a first descent on a different prime scale, \(L_N[2/3,O(1)]\) for its stated \(L_N[1/3,O(1)]\) objective. [Cogentic preprint, §1.2 and §6.1](https://www.alphaxiv.org/abs/2611.unconditional-integer-factorization.pdf)

Short lifts of a fixed modular slope supply only one primitive slope up to sign. If \(g_0/g_1\) and \(g'_0/g'_1\) coincide modulo \(N\) and both denominators are units, their cross product is divisible by \(N\). If both slopes have height at most \(G\) and \(2G^2<N\), the cross product is zero. With a fresh uniform square, choosing slopes after the draw can evade (1) only if the prime union over all choices allowed by the fixed history is sufficiently large. The calculation leaves open correlated square laws and reconstructions using other geometries.
