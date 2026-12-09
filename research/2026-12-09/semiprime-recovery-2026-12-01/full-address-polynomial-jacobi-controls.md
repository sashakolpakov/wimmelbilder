# Polynomial Jacobi scores on a registered address

Let \(N=pq\) be a product of distinct, balanced odd primes. Write \(J(x)=(x/N)\), with value zero on nonunits, and set \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). A registered row supplies an address \(T\) in a prescribed cell and certifies the signs of \(T/2,T-1\) at both input primes. Consider a score \(J(F(T))\) computed on the full numerical address for an explicitly written polynomial of degree \(D\). For cell modulus \(B\) and degree \(D\) at most \(\exp(O(Q_N))\), a public coefficient test yields a factor, a sign determined by the two public Jacobi constraints up to rare zeros, or a mean of size at most \(N^{-1/2+o(1)}\). Products of scores give a simulator for any Boolean function of \(O(Q_N)\) such signs at the same address.

## The two address laws

Fix a unit step \(B\) and a cell \(v\bmod B\). Use the progression \(I=\{t:0\le t<N,\ t\equiv v\bmod B\}\). An address is regular when \(\gcd(t(t-1)(t-2),N)=1\). Fix two signs \(\sigma_{\ell,1},\sigma_{\ell,2}\) for each \(\ell=p,q\). The registered law is uniform on regular \(T\in I\) having these respective local signs at \(T/2,T-1\). The certified source supplies the rows with \(\sigma_{p,1}=\sigma_{p,2}=+1\) on either setup mode. All sixteen sign vectors have the stated law on the good setup. Uniformity concerns a fresh first hit for a specified row in the continuing experiment, where a proper gcd permits direct evaluation. Each sign cell has size at least \(N/(64B)\) for all sufficiently large balanced inputs, by the registered-cell estimate. [Exact first-hit law and cell bounds](registering-a-third-anchor-on-a-small-grid.md)

Put \(j_i=\sigma_{p,i}\sigma_{q,i}\). The public control draws uniformly from \(I\) and keeps regular values with \(J(T/2)=j_1,\ J(T-1)=j_2\). This is the size-weighted mixture of the four true local-sign cells with the specified products. The four cell lower bounds and \(|I|\le N/B+1\) give constant acceptance. A proper gcd may supersede a control draw. Both laws below refer to the continuing experiment, including those exits.

The coefficients of each score may depend arbitrarily on \(N,B,v\), the requested labels, and earlier data independent of the fresh draw conditional on the fixed setup and request. Freeze the coefficients before drawing the scored row. For a predesignated entry, requiring complete coverage of a shared pool changes its first-hit marginal by at most the pool's failure probability in total variation, by coupling with the infinite-stream first hit. Selecting an entry or fitting its polynomial after inspecting that pool requires a separate analysis.

## Four monic square tests

First remove leading coefficients which are zero modulo \(N\). The zero polynomial has score zero. Otherwise take the gcd of the leading coefficient \(c\) with \(N\), returning any proper factor. When \(c\) is a unit, form the four monic polynomials
\[
 P_{ab}=c^{-1}F(X)X^a(X-1)^b,\qquad a,b\in\{0,1\}.
\]
Odd degree precludes a square over either prime field. At even degree \(2s\), the coefficients from degrees \(2s-1\) down through \(s\) uniquely determine a candidate monic square root \(H\) of degree \(s\). At each step subtract the terms in \(H^2\) already known and divide by \(2\). The computation commutes with reduction at both odd primes. Compute \(\gcd(N,\text{all coefficients of }P_{ab}-H^2)\), taking the value \(N\) for a zero residual. A proper gcd is a factor. The value \(N\) certifies a square over the ring. The value \(1\) rules out a square at each prime individually. The four tests take \(O((D+2)^2)\) modular arithmetic operations and \(O(D+2)\) coefficient gcd steps. The earlier polynomial-mask test used a coefficient gcd to compare the multiplicity at zero for a different complete correlation. [Earlier polynomial Jacobi mask bound](dilated-conic-correlation-and-character-test.md#a-check-on-polynomial-jacobi-masks)

If a test certifies a square, put
\[
 s_F=J(c)J(2)^a j_1^a j_2^b .
\]
At every regular \(T\) compatible with the two public Jacobi constraints, \(J(F(T))=s_F\) whenever \(F(T)\) is a unit. This follows by evaluating \(P_{ab}=H^2\) and using \(J(T)=J(2)j_1\). For either address law the probability of a zero score is
\[
 O\!\left(D\left(\frac1p+\frac1q+\frac B N\right)\right).
\]
Indeed each of the at most \(D\) roots at \(\ell\) occurs at most \(|I|/\ell+1\) times in the progression. Apply the cell-size lower bound, then take mixtures for the control.

If all four tests fail with no factor, none of the four twists is a constant times a square over either local field. Monicity justifies testing squares after stripping \(c\), since a monic polynomial which is a scalar times a square has a monic square root.

## Cancellation on the incomplete progression

At a prime \(\ell\), weight \(\chi_\ell(F(x))\) by the regularity and sign-cell indicators. On \(x\notin\{0,1,2\}\) the sign indicator is
\[
 \tfrac14(1+\sigma_{\ell,1}\chi_\ell(x/2))(1+\sigma_{\ell,2}\chi_\ell(x-1)).
\]
Its expansion gives four quadratic character sums with polynomials \(F(X)X^a(X-1)^b\), up to constant factors of modulus \(1/4\). In the four-failure case the zero additive-frequency sum for each twist has absolute value at most \((D+2)\sqrt\ell\) by the multiplicative Weil bound. At frequency \(k\ne0\) the mixed character bound gives the same upper bound, since the additive polynomial \(kX\) has a simple pole at infinity and cannot have the form \(r^\ell-r\). These versions count distinct roots and allow repeated factors in \(F\). Removing \(0,1,2\) costs at most three per sum. [Fu and Wan, Theorems 4.5 and 4.6, extension degree one](https://arxiv.org/pdf/1303.3650#page=15)

The normalized Fourier coefficients of the product of the two local weighted functions are therefore \(O((D+3)^2/\sqrt N)\) by CRT. The progression indicator has normalized Fourier coefficient absolute sum at most \(2+\log N\), by the geometric-series bound and the unit step \(B\). Fourier completion multiplies these bounds by \(N\) for the unnormalized numerator. Division by the sign-cell size gives, uniformly on each cell and on its public mixture,
\[
 \left|\mathbb E J(F(T))\right|
 \le \beta(D),\qquad
 \beta(D)=C\,\frac{B(D+3)^2(2+\log N)}{\sqrt N}
\]
for an absolute constant \(C\). In particular two scores have this bound with \(D=\deg F_1+\deg F_2\) on their product mean whenever the test on \(F_1F_2\) fails on all four twists. [Progression completion](three-anchor-labelled-fourier-readings.md#keeping-part-of-the-address)

## Simulating a packet on one fresh row

Freeze \(r\) dense polynomials \(F_i\), each of degree at most \(D\). Set identically zero coordinates aside with their known output and use \(r\) for the remaining count. Let \(\zeta=C' rD(1/p+1/q+B/N)\) bound the probability of any zero in either law when all the remaining leading coefficients are units. Test these coefficients for a factor first. For each subset \(S\) apply the four tests to \(F_S=\prod_{i\in S}F_i\), including \(F_\varnothing=1\). Any proper factor is an explicit exit. Otherwise let \(L\subseteq\mathbb F_2^r\) consist of the subsets giving a square certificate, and retain the resulting public \(s_{F_S}\).

\(L\) is a subspace. At either prime, take the classes of the \(F_i\) in the multiplicative group of the rational function field modulo squares, constants, \(X\), and \(X-1\). Subset multiplication defines a homomorphism. A trivial class means that multiplying by one of the four twists gives a constant times a polynomial square, by the parities of the irreducible factor multiplicities. The four tests without factor exits make its kernel exactly \(L\) at either prime. When \(\zeta<1\), a compatible address avoiding all roots exists. At that address the products \(\prod_{i\in S}J(F_i(T))=s_{F_S}\) for \(S\in L\) show that the prescribed signs are consistent. Solve the resulting binary linear equations and sample a uniform solution in \(\{\pm1\}^r\), restoring the known zero coordinates afterward.

To check its accuracy, replace accidental zeros in the observed signs by \(+1\), which costs at most \(\zeta\) in total variation. For \(S\in L\), the parity mean after replacement differs from \(s_{F_S}\) by at most \(2\zeta\). For \(S\notin L\), the parity mean differs from zero by at most \(\beta(rD)+2\zeta\), using the score for \(F_S\) before replacement. The uniform solution to the binary equations has parity means \(s_{F_S}\) on \(L\) and zero off \(L\). Walsh Parseval and Cauchy–Schwarz bound total variation between the original ternary score packet and this public simulator by
\[
 \zeta+2^{r/2-1}\bigl(\beta(rD)+2\zeta\bigr).
\]
The same simulator and bound apply to the registered and control laws, so twice this bound controls their packet distance. For \(r=O(Q_N)\) and \(B,D\le\exp(O(Q_N))\) on balanced inputs this is at most \(N^{-1/2+o(1)}\). The subset tests cost \(2^r\,\mathrm{poly}(r,D,\log N)\) bit operations. Thus every Boolean function of the frozen score packet has the same probability up to this error. A decoder receiving the numerical address or other record fields in addition to the packet has further information, beyond the distribution compared here.
