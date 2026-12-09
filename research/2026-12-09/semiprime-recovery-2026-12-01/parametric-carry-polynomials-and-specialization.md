# Parametric carry polynomials and specialization

The integral carry-polynomial family is generically irreducible, even though particular specializations expose integer divisors. A single unrestricted integer parameter already covers every proper divisor with polynomial written length. The missing operation is finding a useful specialization in that large numerical range.

## Generic irreducibility

Let \(D(U)\in\mathbb Z[U]\) be the binary digit polynomial of \(N>1\), with \(D(2)=N\) and degree \(n-1\) for \(n=\lceil\log_2(N+1)\rceil\). The [carry-polynomial receiver](integral-carry-polynomials-and-proper-divisors.md) uses the family

\[
P_{\mathbf C}(U)=D(U)+(2-U)\sum_{j=0}^{r-1} C_j U^j,\qquad r\ge1.
\]

Treat the \(C_j\) as formal indeterminates. In the unique factorization domain \(\mathbb Q[U,C_1,\ldots,C_{r-1}]\), the coefficient of \(C_0\) is \(2-U\). Its constant term in \(C_0\) is coprime to \(2-U\) because its value at \(U=2\) is \(N\ne0\). The polynomial is therefore primitive as a polynomial in \(C_0\). It is linear over the fraction field of that coefficient ring, so Gauss's lemma gives irreducibility in \(\mathbb Q[U,C_0,\ldots,C_{r-1}]\). It has positive \(U\)-degree, and irreducibility in that ring also implies primitivity over \(\mathbb Q[C_0,\ldots,C_{r-1}]\). Thus it stays irreducible as a polynomial in \(U\) over \(\mathbb Q(C_0,\ldots,C_{r-1})\).

Factoring over the generic parameter field consequently returns a single factor. The reducible integer specializations used by the receiver are a different operation.

## One parameter covers all proper divisors

Consider only

\[
P_t(U)=D(U)+(2-U)t,\qquad t\in\mathbb Z.
\]

If \(d\) properly divides \(N\), put \(u=2-d\). Then \(D(u)\equiv D(2)=N\pmod d\), so

\[
t=-D(u)/d
\]

is integral and \(P_t(u)=0\). Here \(u\) has \(O(n)\) bits, and \(t\) has \(O(n^2)\) bits since \(\lvert D(u)\rvert\le n\max(1,\lvert u\rvert)^{n-1}\). This parameter need not lie in the ordinary bounded carry range. Conversely, if \(u\in\mathbb Z\) is a root of \(P_t\), reducing \(P_t(2)=N\) modulo \(2-u\) shows that \(2-u\) divides \(N\). In the range \(1<\lvert2-u\rvert<N\), this gives a proper divisor. The denominator \(2-u\) cannot be zero because \(P_t(2)=N\ne0\).

Thus the one-parameter family contains a proper-root specialization for every composite input, with polynomial written bounds. Testing an addressed specialization by rational polynomial factorization and integer root evaluation takes polynomial bit work. Enumerating the whole parameter interval with the written bound still has numerical-size cost. The zero equation at an addressed \(u\) asks exactly whether the quotient \(-D(u)/(2-u)\) is integral, which is the original divisibility condition on \(2-u\).

## What a shifted resultant measures

Let \(P,Q\in\mathbb Z[U]\) be two such lifts with \(P(2)=Q(2)=N\), \(P\) of positive degree \(p\) and leading coefficient \(a\), and \(Q\) of degree \(q\). Assume \(Q-P=(2-U)R\ne0\), and let \(j_R=\deg R\). For the convention \(\operatorname{Res}(P,Q)=a^q\prod_{P(\alpha)=0}Q(\alpha)\), with roots counted with multiplicity, one has exactly

\[
\operatorname{Res}(P,Q)=a^{q-j_R-1}N\,\operatorname{Res}(P,R).
\tag{1}
\]

Indeed \(Q(\alpha)=(2-\alpha)R(\alpha)\), and the two separate products are \(P(2)/a\) and \(a^{-j_R}\operatorname{Res}(P,R)\). The formula is an equality in \(\mathbb Q\) even if a leading-term cancellation makes \(q-j_R-1<0\).

For a change in just carry position \(j\), write \(R=tU^j\) with \(t\ne0\). The product of the roots of \(P\) is \((-1)^p P(0)/a\), so

\[
\operatorname{Res}(P,Q)=
(-1)^{pj}a^{q-j-1}N\,t^p P(0)^j.
\tag{2}
\]

For odd \(N\) every integral carry lift has odd \(P(0)\). At any prime dividing \(N\) that does not divide the known \(a,t,P(0)\), formula (2) gives exactly the original \(N\)-valuation and nothing further. For an ordinary bounded carry vector, \(\lvert a\rvert,\lvert P(0)\rvert\le 2n+1\). A gcd with those supplied scalars or with \(t\) can be tested directly. A larger perturbation leaves the exact residual operation \(\operatorname{Res}(P,R)\) in (1). These calculations concern those shifted resultants and the generic family. They leave open an affordable search for useful specializations or a different aggregate with a divisor readout.
