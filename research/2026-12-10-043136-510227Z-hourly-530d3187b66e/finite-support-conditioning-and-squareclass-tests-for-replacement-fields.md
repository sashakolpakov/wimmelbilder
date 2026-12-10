# Finite-support conditioning and squareclass tests for replacement fields

This note integrates the PR #4 local-certificate method with the actual small-degree replacement-field constructor. It acquires complete finite-support classification and exact conditional selection. It does not assert a useful member, a generic original-seed embedding, or a complete factoring algorithm.

## 1. The actual finite source

Use the inputs and construction of [the monic replacement-field source](monic-radix-replacement-fields-with-two-prescribed-values.md): odd \(N\), degree \(d\ge3\), \(m\ge2\), \(N<m^d\), a supplied odd prime \(q\nmid N\), a root \(r\not\equiv m\pmod q\), and a primitive row \(v=(A,b)\) with \(q\nmid b\) and \(A\equiv rb\pmod q\). Fix public deterministic tie rules throughout, for example the least eligible choices of \(t\) and \(u\). This specifies one source allowed by that constructor; changing a tie rule is a change of its explicitly specified law.

All its randomness is then a uniform monic irreducible polynomial \(h\) of degree \(d\) over \(\mathbb F_2\). Repeated uniform proposals until irreducibility give exactly that law. Subsequent radix interpolation, binary coefficient lifts and the least valid \(u\in\{0,1,2\}\) are deterministic. Denote the resulting polynomial by \(F_h\). It satisfies
\[
 F_h\bmod2=h,\quad F_h(m)=N,\quad F_h(a)=qt,\quad
 F_h'(a)\not\equiv0\pmod q,\quad
 v_q(F_h(A,b))=v_q(F_h(a))=1.                 \tag{1}
\]
In particular \(h\mapsto F_h\) is injective.

Enumerate the \(2^d\) monic binary polynomials, perform exact irreducibility tests over \(\mathbb F_2\), and apply the original deterministic constructor to each irreducible one. This is the ENTIRE support of this source, with equal weight on its members, in
\[
                    2^d\operatorname{poly}(S)             \tag{2}
\]
bit work; \(S\) is the written input length. At the original \(q=O(m)\) scale, each output has coefficient height \(O(m^2)\) and polynomial written length. This enumeration does not scan private roots, choose the first matching anchor, factor \(N\), or replace the source by the PR's toy law.

## 2. Acquiring and maintaining local sign witnesses

For a chosen \(F=F_h\), put \(K=\mathbb Q[\alpha]=\mathbb Q[X]/(F)\). Supply \(J\) nonzero elements \(\beta_1,\ldots,\beta_J\), represented in the rational power basis. Choose a written prime-search bound \(Y\). At each odd prime \(\ell\le Y\), skip denominators divisible by \(\ell\) and reductions with \(\gcd(F,F')\ne1\). At every degree-one root \(z\in\mathbb F_\ell\) for which the evaluated elements are nonzero, record
\[
 \chi_{\ell,z}(\beta_j)=
 \begin{cases}0,&\beta_j(z)\text{ is a square in }\mathbb F_\ell^\times,\\
               1,&\text{otherwise.}\end{cases}             \tag{3}
\]
Squarefree reduction makes this a valid unramified degree-one local test. If \(\prod_j\beta_j^{e_j}\) is a square in \(K\), every recorded row annihilates \(e\in\mathbb F_2^J\). Thus the rank of these rows is a certified LOWER bound on the span of the written squareclasses. Rank \(J\) proves independence; smaller rank does not prove a dependency.

This has an explicit target-cost acquisition. A sieve through \(Y\), followed if desired by the elementary scan of every \(z\bmod\ell\), costs \(O(Y^2)\operatorname{poly}(S,J,\log Y)\); no least-witness theorem or finite-field factoring oracle is required. Exact modular gcds, evaluations and Euler-criterion signs suffice. Keep only an independent basis of at most \(J\) witness rows, with prime/root/residue certificates. Additional elements in the SAME field extend the columns by evaluation. A replacement field requires rechecking every reused witness; a common residue root does not transfer its squareclass matrix automatically.

For all source members, the invoice is
\[
          2^d(1+Y^2)\operatorname{poly}(S,J,\log Y).        \tag{4}
\]
No assertion is made that a nonsquare has a witness below this \(Y\). The PR's fixed cutoff and degree-13 measurements supply no such assertion for this source.

## 3. Exact global tests do not require a small local witness

For a written nonzero \(\beta\in K\), factor the monic quadratic \(Z^2-\beta\) over \(K\). It has a linear factor if and only if \(\beta\) is a square; the factor supplies an explicit root, verified by multiplication in \(K\).

The unconditional polynomial-time number-field factorization theorem applies to a monic irreducible defining \(F\) and rational power-basis coefficients. A.K. Lenstra, [Factoring polynomials over algebraic number fields](https://ir.cwi.nl/pub/2541/2541D.pdf), Theorem 4.5, printed pp. 253–254, bounds arithmetic counts and integer bit lengths polynomially in the written degrees and logarithmic heights. Section 4.4 uses a denominator multiple involving the whole discriminant, avoiding its integer factorization; a maximal-order or unit-group computation is not an input. The pinned ten-page PDF is 1113646 bytes, SHA-256 66fa64f7da515c8900c40a1d55f73b93159b167afb53c486409ea924ca350ee7. This invocation is a square test and root computation in an already supplied field, not integer factorization.

For the replacement pair, set
\[
 \gamma_v=A-b\alpha,\quad \gamma_a=a-\alpha,\quad
 G(X)=\frac{F(X)-qt}{X-a}.
\]
Since \((a-\alpha)G(\alpha)=qt\),
\[
                  \eta=\frac{\gamma_v}{\gamma_a}
                       =\frac{(A-b\alpha)G(\alpha)}{qt}.   \tag{5}
\]
Its power-basis encoding has polynomial bit length. The known \(q\)-valuations in (1) already show that \(\gamma_v\) and \(\gamma_a\) individually are nonsquares. Their only possible nonempty binary relation is therefore their product, equivalently the square test for \(\eta\). No factorization of \(qt\) or \(F(A,b)\) is needed for this test.

More generally, enumerate all \(2^J\) binary products of the written elements. Their reduced rational encodings have polynomial size in \(S,J\). Exact square testing gives the complete kernel
\[
 \{e\in\mathbb F_2^J:\prod_j\beta_j^{e_j}\in K^{\times2}\}
                                                               \tag{6}
\]
and roots for its nonzero members, in \(2^J\operatorname{poly}(S,J)\) work. Local witnesses are useful screening certificates but are not needed to assert completeness of (6). Combining with (2) costs \(2^{d+J}\operatorname{poly}(S,J)\).

## 4. Exact conditioning, EMPTY, and the inherited private fiber

Let \(E\) be a fully specified predicate on the public parent record and a field \(F_h\), decidable within the preceding budget. Examples are a prescribed finite local-sign pattern, existence of a relation in (6), or a verified modular-readout eligibility condition. Count each \(h\) once, even if its field has many relations. Enumerate every source member and retain exactly those satisfying \(E\). If there are none, output EMPTY. Otherwise sample uniformly among the retained \(h\)'s, using exact integer sampling or reservoir sampling. The output is exactly the ORIGINAL FIELD LAW CONDITIONED ON \(E\); choosing the first qualifying field or weighting by its number of relations would generally give a different law.

This pays the normalizer and handles even a single eligible field. At
\[
 d\asymp(\log N/\log\log N)^{1/4},\quad
 Q_N=(\log N)^{1/4}(\log\log N)^{3/4},\quad
 J=O(Q_N),\quad \log Y=O(Q_N),
\]
with polynomial-bit supplied data, (2), (4) and (6) all cost \(\exp(O(Q_N))\). An extra predicate or readout must be charged at its actual cost. The compiler does not assert nonemptiness or useful factor incidence.

For the private-law claim, condition first on the actual public parent record \(P\). If an inherited private variable \(U\) has law \(\nu_P\), the constructor's fresh \(h\) is independent of \(U\), and \(E=E(P,h)\) uses no unreported private coordinates, then
\[
 \Pr(U\in B,h\in C\mid P,E)
       =\nu_P(B)\Pr(h\in C\mid P,E).                         \tag{7}
\]
Thus this exact conditional selection preserves the inherited private fiber at a FIXED public parent. It does change the unconditional field law unless \(E\) is constant. Resampling random parents until \(E\) succeeds additionally tilts their law by \(\Pr(E\mid P)\), which must be accounted for. Neither a new independent saved-root law nor an old-to-new field isomorphism follows from (7).

Even a simple eligible-family nonemptiness claim needs proof. For example, at \(q=3,b=1\), write \(k=(A-a)/q\), a \(q\)-unit. At the simple \(q\)-adic root, the unit ratio (5) reduces to
\[
                       1+kF'(a)/t\pmod3.                  \tag{8}
\]
The two exact valuation guards require \(F'(a)\ne0\) and this residue nonzero. Its only possible value is then \(2\), a nonsquare. Hence the ratio-square conditional family is EMPTY for this supplied input configuration. This is a local check on this two-element condition, not an obstruction to a different relation pool or a complete algorithm that treats small primes separately.

## 5. A square-denominator calibration with explicit extra inputs

The uncalibrated ratio specializes to \((A-bm)/(a-m)\), whose denominator need not be a known square. There is an actual conditional variant. In addition to the source inputs, require \(r-m\) to be a nonzero square modulo the KNOWN prime \(q\). Acquire the two roots by a standard Las Vegas prime-field square-root algorithm and choose the smaller representative \(c_q=\min(c,q-c)\) in \(\{1,\ldots,(q-1)/2\}\). This canonicalization makes the output independent of the root algorithm's internal randomness; its expected bit cost is polynomial in \(\log q\). Choose the least odd \(c_0\ge\lceil\sqrt m\rceil\) congruent to \(c_q\bmod q\); then \(c_0<\lceil\sqrt m\rceil+2q\). If \(q^2\mid A-b(m+c_0^2)\), replace \(c_0\) by \(c=c_0+2q\); otherwise use \(c=c_0\). Since \(q\nmid bc_0\), the divided difference changes by
\[
 \frac{[A-b(m+(c_0+2q)^2)]-[A-b(m+c_0^2)]}{q}
                       \equiv-4bc_0\ne0\pmod q.           \tag{9}
\]
Thus \(a=m+c^2\) satisfies \(a\equiv r\bmod q\) and \(v_q(A-ab)=1\).

Now \(s=a-m=c^2\) is odd, \(q\nmid s\), and \(a\ge2m\). The original choice \(t\equiv Nq^{-1}\bmod s\), \(s\le t<5s\), with \(t\) odd and \(q\nmid t\), is unchanged. Opposite parities of \(m,a\) retain the irreducible-mod-two interpolation. The original three-choice derivative/valuation repair also applies because its slopes are \(2s\) and \(2skb^{d-1}\), both \(q\)-units. Consequently (1) holds for every accepted binary \(h\) in this calibrated source.

Here \(a,t=O(m+q^2)\). Repeating the explicit coefficient estimate gives
\[
 C_F=O(m(m+q^2)),\qquad
 \log|F(A,b)|=O(\log C_F+d\log(2+|A|+|b|)).                \tag{10}
\]
For \(q=O(m)\) and polynomial-height old rows, \(C_F=O(m^3)\), and the norm bit sizes remain \(O((\log N)/d+d\log\log N)\). This is only a constant-factor logarithmic increase over the original source. Any separately validated \(L_X[1/3,O(1)]\) integer-factor routine would retain the previously stated conditional quarter invoice for these norms; the finite square tests and conditional compiler above do not depend on that routine.

The calibration changes the explicitly specified parent-to-field construction. It does not justify discarding ineligible inherited primes for free: the occurrence or acquisition of \(r-m\) being a square modulo the inherited \(q\) requires its own source analysis.

## 6. Actual saved-root readout and its remaining conditions

Suppose additionally that the parent supplies a saved root
\[
                 Y^2\equiv A-bm\pmod N,\qquad
                 \gcd(A-bm,N)=1.                          \tag{11}
\]
This is an EXTRA source condition. Check \(\gcd(c,N)\); a proper gcd is a factor, while a full gcd does not permit inversion. For a computed \(\xi^2=\eta\), also check the denominator of its reduced rational power-basis representation. A proper gcd with \(N\) again supplies a factor; a full gcd is an unreadable specialization branch, not a free root image. If both denominators are units, evaluate \(\alpha\mapsto m\) and obtain
\[
                    (c\,\xi(m))^2\equiv Y^2\pmod N.        \tag{12}
\]
Both gcds with \(c\,\xi(m)-Y\) and \(c\,\xi(m)+Y\) are directly verifiable. Their nontriviality is not automatic from a global square in the field.

A valid eligibility predicate can include the unit-denominator guard and existence of a field square, choosing the algebraic root independently of \(Y\). If the actual inherited law additionally makes \(Y\) uniform among all roots of its fixed unit square, conditional on the public parent, (7) preserves this law. On an odd input with at least two distinct prime divisors, comparison with the independent fixed root then splits with probability \(1-2^{1-\omega(N)}\ge1/2\). This conclusion is conditional on that inherited fiber theorem; a merely supplied root does not have this distribution automatically. Conditioning instead on the actual gcd-with-saved-root success uses the private root and is not covered by (7); such a verified factor may be returned, but no preserved-fiber claim follows for that success-conditioned sample.

Finally, the small old-row height is material. For \(|A|,|b|=\operatorname{poly}(\log N)\), the public integer \(A-bm\) has size \(O(m\operatorname{poly}(\log N))\), rather than being a generic modular square. There is no acquired all-input embedding of a generic original saved square into such a row. Taking, for example, \(|b|\asymp N/m\) to accommodate generic residues inserts \(d\log|b|\) into (10) and loses the stated small-norm invoice. The constructive gain is the complete finite-support classifier and exact conditional law, plus the explicitly eligible square-denominator variant. Useful support and actual seed incidence remain separate requirements.
