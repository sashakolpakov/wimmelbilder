# Frequent Euclidean pivots in the random-shift AKS test

Let \(N=pq\) with odd primes \(p<q<2p\). Fix \(r\ge1\) coprime to \(N\), before drawing a uniform residue \(c\bmod N\). In the polynomial ring over \(\mathbb Z/N\), set
\[
 H=X^r-1,\qquad F_c=((X+c)^N-X^N-c)\bmod H .
\]
Run ordinary polynomial Euclid on \((H,F_c)\), testing the gcd with \(N\) of each leading coefficient before making the divisor monic. Count a success when such a gcd is a proper factor. For a stated lower bound \(\eta>0\) on the success probability, we give a deterministic search for the factors that uses only \(N,r,\eta\). Its cost comes from two small integer multipliers and a short interval in a scaled Fermat search. The argument covers intermediate divisions even if the final resultant is a unit.

For example, the archive's calculation at \(N=2{,}021{,}027\), \(r=457\), \(c=1\) reports a unit resultant and a leading coefficient of \(1{,}848{,}769\) at the 248th normalization. Its gcd with \(N\) is 2003. A single specified shift supplies no lower bound of useful size on uniform-shift success. The fixed-polynomial, uniformly random coefficient model gives a different distribution from this one-parameter test. The principal subresultant argument for that distinction appeared in the archive's Round 39. [Giménez, Matera, Pérez and Privitelli](https://arxiv.org/abs/2001.03222)

## Quantitative statement

Use a rational lower bound \(0<\eta\le1\). Define
\[
 \delta=\eta/(2r),\quad D=r,\quad S=2r+1,\quad
 K=\lceil256(r+1)(D+1)(S+1)/\delta\rceil,\quad
 T=\lceil8(S+1)K/\delta\rceil,
\]
\[
 R=2(K+ST),\quad J=RK^r,\qquad B=(S-1)J(J-1)/2 .
\]
If \(p>R\) and \(B<p\), success probability at least \(\eta\) implies
\[
 |Aq-Cp|\le B \qquad\text{for some }1\le A,C\le 2K+1 .
\]
Small prime factors through \(R\) can be tested directly. In the range \(B<\sqrt{N/2}\) this gives a deterministic algorithm costing
\[
 O\!\left(R+K^2(1+B^2/\sqrt N)\right)
\]
times a polynomial in the bit lengths of \(N,B,R\) and the stated parameters. The test can run on an input without knowing whether its success premise holds. Every factor returned is verified by division.

Write \(L=\log N\), \(Q=L^{1/4}(\log L)^{3/4}\). For \(K,R\le\exp(O(Q))\) and \(B\le N^{1/4}\exp(O(Q))\), the algorithm costs \(L_N[1/4,O(1)]\). In particular \(\log B=O((r+1)\log((r+2)/\eta))\). For \(\eta\ge L^{-a}\) with fixed \(a\), the cost bound holds for \(r\le c_a L/\log L\) with a sufficiently small positive constant \(c_a\). These are implications from a success frequency on the actual input.

## Which polynomial must vanish

Over either prime field, for \(0\le j<r\) take the determinant \(P_j(F)\) of the map from pairs \((U,V)\) to the coefficients of \(UH+VF\) in degrees \(j\) through \(2r-2-j\), using \(\deg U<r-1-j\), \(\deg V<r-j\). This square matrix has \(2r-1-2j\) rows. Its determinant has total degree at most \(r-j\) in the coefficients of \(F\). For \(F=X^j\), the \(V\) columns span the degrees from \(j\) through \(r-1\), and the \(U\) columns have distinct successive leading degrees starting at \(r\). The determinant is then a unit in every characteristic. The initial leading coefficient is \(P_{r-1}\).

These determinants are the principal subresultant coefficients up to signs. If all are nonzero in a field, the successive divisor degrees are \(r-1,r-2,\ldots,0\). If this happens at both primes, the Chinese remainder theorem keeps the two monic Euclidean calculations in step, with an invertible leading coefficient at every step. By a union bound, a proper pivot with probability \(\eta\) implies that for one of the two primes \(\ell\) and one fixed \(j\), at least \(\delta\ell\) values of \(c\bmod\ell\) satisfy \(P_j(F_c)=0\). [Lombardi, Roy and Safey El Din on subresultant degree gaps](https://perso.lip6.fr/Mohab.Safey/Articles/jsc_resultant.pdf)

Let \(m=N/\ell\). Over \(k=\overline{\mathbb F}_\ell\) the roots \(\zeta_i\) of \(H\) are distinct, and \(\xi_i=\zeta_i^\ell\) are distinct and nonzero. For \(c\in\mathbb F_\ell\), Frobenius gives
\[
 F_c(\zeta_i)=(c+\xi_i)^m-\zeta_i^N-c .
\]
Replace \((c+\xi_i)^m\) by independent indeterminates \(Y_i\). Interpolating the resulting \(r\) values is an invertible affine change of the \(Y_i\) over \(k(c)\). Thus the determinant becomes a formally nonzero polynomial \(G(c,Y_1,\ldots,Y_r)\) of total degree at most \(D=r\). We next use its vanishing on those \(\delta\ell\) actual scalars.

## A prime-line estimate for distinct shifts

Here are the details of the auxiliary-polynomial estimate, specialized to this application. The argument uses the project's Wronskian estimate for frequent relations on the prime line. It is included to make the dependence on the growing number of shifts explicit. Put \(W_i(Z)=(Z+\xi_i)^m\), so \(\sum_i\deg W_i=rm<2r\ell\). Let \(D_0=Z\prod_i(Z+\xi_i)\). This polynomial has degree at most \(S\). Assume \(\ell>R\).

For \(0\le a<R\), \(0\le b_i<K\), set \(y_{ab}=Z^a\prod_i W_i^{b_i}\). Its logarithmic derivative has only simple poles among the roots of \(D_0\) and vanishes at infinity. Consequently \(U_j=D_0^j y_{ab}^{(j)}/y_{ab}\) is a polynomial of degree at most \(j(S-1)\). This follows from \(U_{j+1}=D_0U_j'+(U_1-jD_0')U_j\) and \(U_0=1\).

Form \(\Psi=\sum c_{abh}Z^{\ell h}y_{ab}\) with \(0\le h<K\). For each \(j<T\) impose that \(G\) divides \(\sum c_{abh}Z^{a+h}Y^bU_j\) as a polynomial in \(Z,Y\), where \(G\)'s scalar variable is \(Z\). In the individual-degree box of lengths \(E=R+K+ST=3R/2,K,\ldots,K\), this costs at most \(DK^r+rDEK^{r-1}\) linear conditions per \(j\). Indeed, multiples of \(G\) include the injective image of the box shortened in each direction by that variable's degree in \(G\). The fraction of the \(RK^{r+1}\) unknowns used in all conditions is at most
\[
 TD/(RK)+rDTE/(RK^2) <1
\]
by \(R\ge2T\) and \(T\le9(S+1)K/\delta\). Choose a nonzero coefficient array. Off the roots of \(D_0\), each counted scalar satisfies \(\Psi=\cdots=\Psi^{(T-1)}=0\), because \(c^\ell=c\) and the Frobenius powers have derivative zero. At least \(\delta\ell/2\) scalars remain. Since \(T<\ell\), these zeros have multiplicity at least \(T\). But \(\deg\Psi<R+\ell K(S+1)<T\delta\ell/2\) if \(\Psi\ne0\). Hence \(\Psi\) vanishes identically.

Grouping by \((a,b)\) now gives a nontrivial dependence of the \(J\) labeled columns \(y_{ab}\) over \(k(Z^\ell)\), the constants of ordinary differentiation. Take a minimal dependent family of \(s+1\) columns. Every \(s\)-column Wronskian using derivatives of orders \(0,\ldots,s-1\) is nonzero. To see the criterion, divide each column function by the first, use the product rule, expand at the resulting constant column, and induct on the derivatives of the remaining quotients. A constant-linear dependence among those derivatives would give one among the original functions. The minors obtained by deleting a column are therefore nonzero and have ratios in the constant field, by the cofactor identity and uniqueness of the dependence up to scale. [Bostan and Dumas on Wronskians in positive characteristic](https://mathexp.eu/bostan/publications/BoDu10.pdf)

Each minor, after factoring its column monomials, has common denominator \(D_0^{s(s-1)/2}\) and a numerator of degree at most \((S-1)s(s-1)/2\le B\). Two columns in the family have different \(b\), since the powers \(Z^a\), \(a<R<\ell\), are independent over \(k(Z^\ell)\). Their ratio is a constant-field factor times a ratio of polynomials of degrees at most \(B\). Choose an index where their \(b_i\) differ. At \(Z=-\xi_i\), only \(W_i\) vanishes, and \(Z\ne0\). The valuation of a constant-field factor is divisible by \(\ell\). It follows that
\[
 |v m-h\ell|\le B,\qquad 1\le v<K
\]
for some integer \(h\), after orienting the quotient to make \(v>0\). Under \(B<p\le m,\ell\) we have \(1\le h\le2K+1\), since \(m<2\ell\). Either order of the two primes gives the claimed pair of multipliers.

## Recovering the factors

Test for a divisor through \(R\). For every positive pair \(A,C\le2K+1\), check their gcds with \(N\), returning any proper divisor and skipping nonunits. For all potentially useful pairs both are units after the small-factor check, since \(R>2K+1\). Search integer \(s\) from \(\lceil2\sqrt{ACN}\rceil\) through that value plus \(\lceil B^2/(2\lfloor\sqrt N\rfloor)\rceil\). Indeed, for the promised pair
\[
 (Aq+Cp)^2-4ACN=(Aq-Cp)^2,\qquad
 Aq+Cp-2\sqrt{ACN}\le B^2/(2\sqrt N).
\]
When \(s^2-4ACN\) is a square \(d^2\) of the required parity, test the gcds of \((s\pm d)/2\) with \(N\). At the promised pair these are \(p,q\) in some order. The Wronskians and their determinants are used only to prove the size of the search interval. The recovery algorithm never constructs them.

The proof needs density on the whole scalar line at a witnessing prime. Choosing only \(c=1,2,3\) can repeatedly hit exceptional points without meeting a density usable in this bound. Larger ranks enter through \(K^r\) in \(B\). The argument leaves open whether the project's prescribed shifts find proper factors frequently enough, across all inputs, to give the requested factoring algorithm.
