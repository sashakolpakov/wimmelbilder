# Unramified squareclasses in prime-lift replacement-field pencils

This constructs a paid field family whose distinguished ratio has an everywhere-unramified quadratic squareclass. Complete quarter-cost global-square selection remains available, but triviality of the class character or an odd-class-number frequency is NOT supplied.

Use the [prime-lift adjacent construction](prime-lift-square-cofactors-and-adjacent-replacement-fields.md) and [norm-preserving parity selector](complete-square-searches-on-norm-preserving-replacement-field-pencils.md). Prime acquisition retains its separate analytic dependence; the stated contract is Section 3 of [the fixed-half-plane prime supplier](prime-suppliers-from-a-fixed-zero-free-half-plane.md), not a full-proof audit of its literature input.

## 1. Exact coprime lift law

Retain odd \(N>1\), \(5\nmid N\), public \(y\), its saved uniform unit-root fiber, and a certified prime \(\ell\equiv-y\bmod N,\ \ell\equiv79\bmod200\), acquired independently of the private root conditional on \(y\). Put
\[
 q=5,\quad U=-\ell,\quad A=m-\ell,\quad a=m+1,\quad
 b=1,\quad V=-\ell-1=5k.
\]
Then \(8\mid k,\ 5\nmid Uk,\ \gcd(U,N)=1\). Let \(\zeta_0\in(0,\ell)\) be the companion's canonical root of \(N/5\bmod\ell\).

Replace its bounded lift by this exact law. Set \(M=|V|N\); draw \(j\) uniformly in \(\{0,\ldots,M-1\}\), set \(\zeta=\zeta_0+j\ell\), and reject unless \(\gcd(\zeta,M)=1\). Since \(\ell\) is a unit modulo \(M\), acceptance is \(\varphi(M)/M\ge1/(1+\log_2M)\). This follows by ordering distinct primes and telescoping \(p_i/(p_i-1)\le(i+1)/i\). No totient value is needed. Fresh rejection gives exactly the uniform good-index law in expected polynomial bit work. A proper \(\gcd(\zeta,N)\) may instead terminate with a factor; conditional on a good output its law remains uniform by independent trials.

Every retained \(\zeta\) is odd and a unit modulo \(5VN\), because \(40\mid V\). With \(t=\zeta^2,\ T=5t\),
\[
 5t\equiv N\bmod\ell,\qquad \gcd(t,5UVN)=1,\qquad
                \log t=O(\log N+\log\ell).                 \tag{1}
\]
Indeed \(\zeta=O(N\ell^2)\). This is a newly specified law, not unpaid conditioning of the old one.

Apply the adjacent construction and its exact-norm CRT
\[
 R\equiv1+\epsilon|Uk|/2\bmod|Uk|,\quad R\equiv2\bmod5,
                      \quad \epsilon=h'(a)\bmod2.
\]
The resulting monic irreducible \(F\), of even degree \(d\ge8\), satisfies
\[
 F(m)=N,\quad F(a)=T,\quad F(A)=TR^2,\quad F\bmod2=h.         \tag{2}
\]
Also \(\gcd(R,5UV)=1\): \(R\) is odd, nonzero modulo five, one modulo \(U\), and one modulo every odd prime of \(k\). The half-modulus term is divisible by those odd primes because \(8\mid k\). Thus
\[
                         D=tR\text{ is odd},\qquad
                                  \gcd(D,5UV)=1.          \tag{3}
\]
These gcds can be verified directly without factorization. Polynomial-size \(\ell\) gives polynomial written lengths and coefficient logarithm \(O(d\log N)\).

## 2. Composite-modulus Hermite and derivative repair

Set \(C_3=8q(X-m)(X-a)(X-A)\). Then \(C_3'(a)=-8qV\) and \(C_3'(A)=8qUV\), both units modulo \(D\). Since \(A-a=V\) is also a unit, extended gcd and two-point interpolation produce a linear polynomial \(H\), with canonical coefficients modulo \(D\), satisfying
\[
 H(a)\equiv\frac{1-F'(a)}{-8qV},\qquad
 H(A)\equiv\frac{1-F'(A)}{8qUV}\pmod D.                     \tag{4}
\]
For \(D=1\) this is vacuous. The monic polynomial \(F_2=F+C_3H\) preserves (2), irreducibility modulo two, and the prescribed five-adic square, and has
\[
                         F_2'(a)\equiv F_2'(A)\equiv1\bmod D. \tag{5}
\]
The correction has degree at most four and polynomial coefficient length.

Test \(\gcd(F_2'(m),N)\). A proper gcd factors. For a whole-\(N\) gcd, add
\[
                         8q(X-m)(X-a)^2(X-A)^2.           \tag{6}
\]
Its derivative at \(m\) is the unit \(8qU^2\bmod N\); its derivatives at \(a,A\) vanish exactly. Thus one addition restores the unit derivative at \(m\), preserving (2), (5), and the local data. Degree five is below \(d\). No coprimality of \(D,N\) is assumed.

## 3. Uniform positive family and retained readout guard

Use the adjacent companion's compact barrier
\[
 B_*=(X-m)^2(a-X)(X-A)^2(1+X^2)^{(d-6)/2}
\]
with coefficient \(\lambda\) a positive multiple of \(8qD\). For the entire written interval \(|J|\le J_{\max}\), use the SIMPLE cubic
\[
                       B_D=8qD(X-m)(a-X)(X-A).            \tag{7}
\]
Replace the coefficient bound by \(C'=C+J_{\max}\|B_D\|_1\) throughout the derivative bound, protected-neighborhood radius, and final barrier inequality before choosing \(\lambda\). Then \(F_J=F_2+\lambda B_*+JB_D\), with (6) included if used, is positive on \([A,a]\), preserves (2), and satisfies (5) for every parameter. All written lengths remain polynomial.

The known nonzero scalar \(D\) changes neither the cubic's simple roots nor its degree. Therefore the infinity prime-cycle, paired-sign certificate, parity resolvents and complete listing apply unchanged for \(d=p+3,\ p\ge5\) prime. This is a new actual parameter law, not the uniform law of the unscaled pencil.

The derivative at \(m\) DOES vary under (7). For each retained global square, test its gcd with \(N\): a proper gcd factors, gcd one permits specialization, and gcd \(N\) excludes that parameter. The per-parameter guard remains mandatory; no neighboring parameter is automatically substituted.

## 4. Maximal-order valuation proof

Let \(K_J=\mathbb Q(\alpha)\), \(F_J(\alpha)=0\), and \(\eta=(A-\alpha)/(a-\alpha)\). For an odd rational prime \(r\mid tR\), \(r\nmid5V\). If \(r\mid t\), the distinct residues \(a,A\bmod r\) are simple roots by (2),(5), hence give unramified degree-one Hensel factors. At the factor near \(a\), the denominator valuation is \(v_r(F_J(a))=v_r(t)\), even because \(t=\zeta^2\); the numerator is a unit. At the factor near \(A\), the numerator valuation is \(v_r(F_J(A))=v_r(t)+2v_r(R)\), also even, and the denominator is a unit. Only the indicated linear factor contributes to each evaluation norm; all other local factors have both elements units.

If \(r\mid R\) but \(r\nmid t\), only the simple \(A\) factor matters, with numerator valuation \(2v_r(R)\). If \(r\nmid5tR\), both norms are units, so both elements are units at every maximal-order place above \(r\), including index primes. At five, the actual square at every completion is retained. Thus every odd-place valuation of \(\eta\) is even. Removing a local uniformizer square leaves a unit, whose quadratic algebra in odd residue characteristic is split or unramified.

At two, irreducibility modulo two gives the unramified degree-\(d\) completion. The denominator is a unit, and \(8\mid A-a\), so \(\eta\equiv1\bmod8\) is a square by strict Hensel lifting. At every real embedding, interval positivity puts the roots outside \([A,a]\), where the ratio is positive. Hence \(K_J(\sqrt\eta)/K_J\) is trivial or everywhere unramified, with dyadic and real places split.

This proof concerns actual maximal-order places, not merely a formal parity vector. Acquiring the family required no factorization of \(tR\), discriminant computation, maximal-order algorithm, or ideal enumeration.

## 5. Class character and cost

The ordinary Hilbert class field theorem identifies everywhere-unramified abelian extensions, including real-place splitting, with quotients of the ordinary class group. Our quadratic character therefore factors through \(\mathrm{Cl}(K_J)/2\mathrm{Cl}(K_J)\), and it is trivial exactly when \(\eta\) is a global square. Odd class number is sufficient. These conventions and statements are [Kedlaya, Definition 2.1.2 and Theorem 2.1.3](https://kskedlaya.org/cft/sec_hilbert.html), freshly checked here; they supply no class-number distribution.

Section 1's rejection is paid by its inverse-polynomial unit density. All later operations are polynomial in written length. With \(\log\ell=O(\log N)\), quarter-scale \(d\), and polynomial \(\log J_{\max}\), exhaustive binary-\(h\) and parity-curve selection has the established \(L_N[1/4,O(1)]\) invoice. Scalars \(D_h\) and repairs may depend on \(h\); each is computed, and each actual pair is counted once. Distinct \(h\)'s remain distinguished modulo two.

The new lift law, Hermite repair, positive base, and scaled slope are all included in the source. Conditional public selection preserves the saved-root fiber; an eligible global square gives the same conditional factor readout. This does not assert that the former source was already unramified. The character may remain nontrivial throughout the written family, so the square list may be EMPTY. Neither odd-class-number frequency nor useful all-input incidence is acquired.
