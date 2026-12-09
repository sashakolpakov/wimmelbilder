# Rounded nearest-sum exponents and local-order coverage

This note counts the actual rounded exponents
\[
 F_u(N)=N+1-\lceil2\sqrt N\rceil-u,\qquad 0\le u<E,
 \tag{1}
\]
on balanced distinct prime pairs. It allows a scale-dependent written polynomial stripping integer \(G(N)\). The result concerns prime support and local identities for fresh uniform units, not every proper-gcd exit or an arbitrary factoring algorithm. Shared collision searches for these exponents are priced separately in [the strided receiver](../sharing-strided-exponent-intervals-for-factor-witnesses.md).

Let \(R\) be a large dyadic integer, let \(\mathcal P_R\) be the primes in \([R,2R]\), and write \(H=|\mathcal P_R|\asymp R/\log R\), by the [prime number theorem](https://dlmf.nist.gov/27.2.E3). The population is the ordered pairs of distinct \(p,q\in\mathcal P_R\), with \(N=pq\). Fix before choosing the pair a formally nonzero polynomial \(G\in\mathbb Z[X]\), of degree \(d\), and put
\[
 B=\log_2\operatorname{content}(G),
\]
where content is the positive gcd of its coefficients. A fixed positive stripping integer is the constant-polynomial case. Let \(E\ge1\) be an integer, and assume \(E<(R-1)^2\). The latter condition holds eventually whenever \(E=\exp(O(Q_N))\), uniformly in the band, for \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\).

## An integer count for rounded square-root bands

For fixed \(p\in[R,2R]\), integers \(\ell\ge2\), and \(1\le E\le\ell\), the number of integers \(q\in[R,2R]\) satisfying
\[
 \left\lfloor(\sqrt p-\sqrt q)^2\right\rfloor
 \in\bigcup_{j\ge0}[j\ell,j\ell+E-1]
\]
is
\[
 O\!\left((E+1)R/\ell+\sqrt{RE}+1\right),
 \tag{2}
\]
with an absolute implied constant. No assertion about primes in progressions is used.

Put \(t=(\sqrt p-\sqrt q)^2\). Its range is contained in \([0,(\sqrt2-1)^2R]\). The condition is exactly \(t\in\bigcup_{j\ge0}[j\ell,j\ell+E)\). On the two monotone sides of \(q=p\), the inverse functions are
\[
 q=p+t\pm2\sqrt{pt},\qquad
 \left|\frac{dq}{dt}\right|\le1+\sqrt{2R/t}.
\]
The initial band contributes \(O(\sqrt{RE}+1)\): its length is \(O(E+\sqrt{RE})\) when \(E\le R\), and otherwise the entire domain has only \(O(R)\) sites. Each later band contributes
\[
 O\!\left(E+E\sqrt{R/(j\ell)}+1\right).
\]
There are \(O(R/\ell)\) later bands. The bound \(\sum_{j=1}^Jj^{-1/2}\le2\sqrt J\) proves (2), including \(\ell>R\). Splitting at \(q=p\), clipping the intervals, and integer endpoint rounding affect only these constant factors.

## A polynomial strip and simultaneous factor coverage

Let \(Y>\max(E,2)\). Write \(\Psi(X,Y)\) for the number of positive \(Y\)-smooth integers at most \(X\). Call a pair exceptional if \(G(pq)=0\), or if for at least one of its primes \(r\in\{p,q\}\), every prime \(\lambda>Y\) dividing \(r-1\) divides
\[
 G(pq)\prod_{0\le u<E}F_u(pq).
\]
The fraction of exceptional pairs is at most
\[
 O\!\left(
 \frac{\Psi(2R,Y)+(B+d+E+1)(1+R/Y)+\sqrt{RE}}{H-1}
 \right),
 \tag{3}
\]
or one if the displayed bound is larger. Numerical zeros of \(G\) are included; no numerical zero of an \(F_u\) occurs in this parameter range.

To prove this, first fix the orientation \(r=p\). The exact integer identity
\[
 F_u(pq)=(p-1)(q-1)
       +\left\lfloor(\sqrt p-\sqrt q)^2\right\rfloor-u
 \tag{4}
\]
shows \(F_u(pq)\ge(R-1)^2-(E-1)>0\).

There are at most \(\Psi(2R,Y)\) choices of \(p\) with \(p-1\) \(Y\)-smooth. There are at most \(B\) distinct prime divisors of the content. Excluding each \(p\) for which one of these primes \(\lambda>Y\) divides \(p-1\) removes at most \(O(B(1+R/Y))\) integer choices of \(p\). Charge every \(q\) for these excluded rows.

For each remaining \(p\), choose a prime \(\lambda>Y\) dividing \(p-1\), depending only on \(p\). The polynomial \(G\) is nonzero modulo \(\lambda\), and
\[
 G(pq)\equiv G(q)\pmod\lambda.
\]
Thus \(\lambda\mid G(pq)\) holds for at most \(O(d(1+R/Y))\) integer choices of \(q\). This also charges all numerical zeros \(G(pq)=0\) on this row. For every other \(q\), coverage of \(p-1\) requires \(\lambda\mid F_u(pq)\) for some \(u<E\). By (4) this is precisely the rounded-band event in (2), with modulus \(\lambda\), giving
\[
 O\!\left((E+1)R/Y+\sqrt{RE}+1\right)
\]
further choices. Divide the row totals by \(H(H-1)\), and exchange \(p,q\) for the second orientation. A union bound suffices; the two predecessor events need not be independent. This proves (3).

On inputs where \(G(N)\ne0\), if a nonzero integer \(Z_N\) has prime support contained in the support of \(G(N)\), all the \(F_u(N)\), and the primes at most \(Y\), then
\[
 \min_{r\in\{p,q\}}
 \frac{r-1}{\gcd(r-1,|Z_N|)}\le T,\qquad T\le Y,
 \tag{5}
\]
can occur only on the exceptional population. Arbitrary multiplicities in \(Z_N\) do not repair a missing prime \(\lambda>Y\).

## Fresh-base probabilities and their amplification

Off that population there are primes \(\lambda_p,\lambda_q>Y\) dividing \(p-1,q-1\), respectively, missing from the entire allowed exponent support. For a fresh uniform unit \(g\bmod N\) and any nonzero \(Z_N\) as above, chosen independently of \(g\),
\[
 \Pr\bigl[g^{Z_N}=1\bmod p\ \hbox{or}\ g^{Z_N}=1\bmod q\bigr]
 \le 1/\lambda_p+1/\lambda_q<2/Y.
 \tag{6}
\]
Indeed any local identity forces the image of \(g\) in the cyclic quotient of order \(\lambda_r\) to be trivial. Reduction of a uniform unit has the required uniform cyclic law. The same upper bound holds for the union of local identities for any preselected collection of supported exponents: the necessary trivial image is common to all of them. No factor equal to the number of exponents is needed.

For \(A\) fresh trials, a union bound gives \(2A/Y\) off the exceptional population. This is a statement about those local-hit events. It neither bounds unrelated intermediate gcd exits nor covers arbitrary base-dependent exponent constructions. A polynomial chosen as a function of the input from outside the fixed scale catalog is also outside (3). Random catalogs independent of the prime pair obey (3) after conditioning, when their budgets are uniform. A fixed finite polynomial catalog can instead be included through its formal product, charging total degree and log content.

## Subexponential size of the covered population

Put \(L=\log R\) and
\[
 s=\sqrt{L\log L/2},\qquad Y=e^s.
\]
The elementary Rankin calculation in [the polynomial-exponent coverage note](../local-order-multiples-and-polynomial-exponent-coverage.md#size-of-the-exceptional-prime-population) gives
\[
 \Psi(2R,Y)/R\le \exp(-(1-o(1))s).
\]
It uses the Euler product with \(\sigma=1-(\log(L/s)-3\log\log(L/s))/s\); the logarithm of the Euler-product factor is \(o(L/s)\). The same bound stated there for \(3R\) includes \(2R\).

If \(\log(B+d+E+2)=o(s)\), (3) is consequently
\[
 \exp(-(1-o(1))s)
 =\exp\!\left(-(\tfrac12-o(1))
                 \sqrt{\log N\log\log N}\right)
 \tag{7}
\]
uniformly in the balanced band. The \(\sqrt{RE}\) term contributes only \(\exp(-L/2+o(s))\) up to logarithms. If also \(\log A=o(s)\), the fresh-trial term \(2A/Y\) has the same upper scale. All these hypotheses hold for \(B,d,E,A=\exp(O(Q_N))\), and \(T=\exp(O(Q_N))\) is then less than \(Y\) eventually.

This extends the prime-support census to the actual rounded nearest-sum exponents, whose dependence on \(N\) is not an ordinary polynomial. It does not rule out other \(N\)-dependent arithmetic sources, different readouts, or success through separately analyzed proper-gcd exits. No all-input factoring bound follows from this population estimate.
