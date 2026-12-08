# Finite-index toric Gauss sums at binary precision

A sparse phase admits an exact scalar algorithm whose exponential parameters are the number of field coordinates and the index of its monomial image. Each Gauss factor is computable in polynomial time in the field degree and the requested binary precision. Thus neither enumeration of the field nor enumeration of the Dwork multiplicity tuples is needed when the image index is small. A construction meeting this condition for the integer factoring count remains to be supplied.

## The finite-index scalar algorithm

Let \(q=2^h\), \(m=q-1\), and
\[
P(X)=a_0+\sum_{j=1}^s a_jX^{v_j}
\quad\text{on }\mathbb F_q^b,
\]
with distinct nonconstant monomials, nonzero \(a_j\), nonnegative integer exponents supplied in binary, and \(D=\max(1,\max_j\sum_kv_{j,k})\). Write \(\psi(x)=(-1)^{\operatorname{Tr}(x)}\). The exponent matrix \(A\) has rows \(v_j\). Let \(\delta\) be the index of the image of the homomorphism
\[
(\mathbb F_q^\times)^b\longrightarrow(\mathbb F_q^\times)^s,\qquad
x\longmapsto(x^{v_j})_j.
\]
There is an exact algorithm for \(S(P)=\sum_x\psi(P(x))\bmod2^\nu\) with bit cost
\[
2^{\min(b,s)}\delta\operatorname{poly}(h,s,b,\nu,\log(D+1)).
\tag{1}
\]
The polynomial exponent is absolute. Given an irreducible field polynomial, the algorithm is deterministic; constructing that polynomial has expected polynomial cost. No factorization of \(q-1\), primitive field element, or discrete logarithm is an input.

For a coordinate face \(J\subseteq[b]\), set the coordinates outside \(J\) to zero and those inside \(J\) to nonzero values. Let \(R(J)\) be the rows whose supports lie in \(J\), put \(r_J=|R(J)|\), and let \(A_J\) retain those rows and the columns in \(J\). Let \(\delta_J\) be the corresponding image index. The projection of the full image onto these rows is precisely this face image: those monomials never used the omitted coordinates. The resulting surjection between quotient groups gives \(\delta_J\mid\delta\).

Let \(\omega(x)\) be the Teichmüller lift of a nonzero field element, and define, for \(0\le u<m\),
\[
G(u)=\sum_{x\ne0}\omega(x)^{-u}\psi(x).
\]
The annihilator of the face image is
\[
K_J=\{u\in(\mathbb Z/m\mathbb Z)^{r_J}:A_J^{\mathsf T}u=0\},
\qquad |K_J|=\delta_J.
\]
Character orthogonality and the constant fiber size of the monomial map give
\[
S_J=\psi(a_0)m^{|J|-r_J}
 \sum_{u\in K_J}\prod_{j\in R(J)}\widehat a_j^{\,u_j}G(u_j).
\tag{2}
\]
Indeed the image indicator is \(\delta_J^{-1}\sum_{u\in K_J}\prod y_j^{-u_j}\), while each image point has \(\delta_Jm^{|J|-r_J}\) preimages. In each separated coordinate the change \(z=a_jy_j\) contributes \(\widehat a_j^{u_j}G(u_j)\). Negative exponents on \(m\) in (2) are interpreted as inverses of this odd integer; they lose no binary precision. Empty faces, no surviving monomials, rank defects, and \(m=1\) are included. Finally \(S(P)=\sum_J S_J\).

For explicit enumeration, compute a Smith form \(UA_J^{\mathsf T}V=\operatorname{diag}(d_1,\ldots,d_\rho,0,\ldots)\). Write \(u=Vz\). For \(i\le\rho\), take
\[
z_i=\frac{m}{\gcd(d_i,m)}t_i,\quad
0\le t_i<\gcd(d_i,m);
\]
the other \(r_J-\rho\) coordinates range freely modulo \(m\). This enumerates each annihilator element once, with
\[
\delta_J=m^{r_J-\rho}\prod_{i=1}^{\rho}\gcd(d_i,m).
\tag{3}
\]
Integer Smith forms and their transformations have polynomial bit cost in their binary matrix input. [Kannan–Bachem, polynomial normal-form algorithm](https://doi.org/10.1137/0208040). The gcds in (3) need no prime factors. Teichmüller coefficient lifts and their integer powers also have polynomial bit cost at precision \(\nu\).

## Computing one binary Gauss factor

For \(u=0\), \(G(0)=-1\). For \(0<u<m\), the Gross–Koblitz formula at \(p=2\) is
\[
G(u)=-(-2)^{s_2(u)}
\prod_{i=0}^{h-1}\Gamma_2\!\left(\frac{2^iu\bmod m}{m}\right).
\tag{4}
\]
Here the residues are in \([0,m)\) and \(\Gamma_2\) is Morita's continuous binary gamma function. The minus sign matches our unnegated sum. Robert's proof applies to all primes and treats the binary case explicitly; his Appendix 2 identifies the splitting-function character with the finite-field additive character. [Robert, Theorem 4, pp. 167–169](https://www.numdam.org/article/RSMUP_2001__105__157_0.pdf#page=12). The same binary formula is written in [Göloğlu–McGuire–Moloney, §7, equation (7)](https://arxiv.org/pdf/1005.4548#page=9).

The following elementary product algorithm supplies the precision cost in (4). For a nonnegative integer \(a\), with the continuous value at zero, write
\[
\Gamma_2(a)=(-1)^a\prod_{\substack{1\le j<a\\j\ {\rm odd}}}j.
\]
For precision \(\nu\ge1\), values at arguments congruent modulo \(2^{\nu+1}\) agree modulo \(2^\nu\). For nonnegative integer arguments, shifting by \(2^{\nu+1}\) leaves the sign unchanged and multiplies by a block containing every odd residue modulo \(2^\nu\) twice. Its product is one: the product of all units has square one, by pairing each unit with its inverse. Iteration and continuity give the claim on \(\mathbb Z_2\). Thus a rational argument with odd denominator is replaced by its least residue \(a\) modulo \(2^{\nu+1}\).

Put
\[
B_k(X)=\prod_{i=0}^{2^k-1}(2i+1+2X).
\]
Every degree-\(d\) coefficient is divisible by \(2^d\). Consequently all degrees \(d\ge\nu\) vanish as polynomials modulo \(2^\nu\), before any evaluation or shift. Starting at \(B_0(X)=1+2X\), use
\[
B_{k+1}(X)=B_k(X)B_k(X+2^k)\pmod{2^\nu},
\tag{5}
\]
keeping degree below \(\nu\). Translation by an integer is safe because each discarded coefficient already vanishes modulo \(2^\nu\); this is stronger than formal truncation modulo \(X^\nu\) alone. Build these polynomials for \(k\le\nu\). Schoolbook multiplication, integer translation by binomial coefficients, and coefficient reduction take polynomial time in \(\nu\).

The odd product below \(a\) has \(L=\lfloor a/2\rfloor\) factors \(2i+1\), \(0\le i<L\). Decompose this interval into its at most \(\nu+1\) consecutive binary blocks. A block of length \(2^k\) beginning at \(i=t\) has product \(B_k(t)\), so (5) evaluates the entire product in polynomial time in \(\nu\). The case \(a=0\) gives the empty product one. Reduction of each argument in (4), its at most \(h\) gamma evaluations, and the power of \(-2\) therefore cost \(\operatorname{poly}(h,\nu)\). When \(s_2(u)\ge\nu\), that Gauss factor vanishes at the requested precision. Equations (2)–(5) prove the \(2^b\delta\) version of (1), charging every retained character term.

## Aggregating faces by character support

There is a second implementation using one Smith form and at most \(\delta2^s\) summands. Let \(K=\ker(A^{\mathsf T}\bmod m)\). For \(u\in K\), put \(S_u=\{j:u_j\ne0\}\), define \(U(V)=\bigcup_{j\in V}\operatorname{supp}(v_j)\) for a row set \(V\), and put
\[
A_u=\prod_{j\in S_u}\widehat a_j^{u_j}G(u_j).
\]
The kernel \(K_J\) embeds into \(K\) by extending missing row coordinates by zero. Its image consists exactly of the \(u\) whose nonzero coordinates lie in \(R(J)\), equivalently \(J\supseteq U(S_u)\). Thus (2), summed over faces, becomes
\[
S(P)=\psi(a_0)\sum_{u\in K}A_u
\sum_{T\subseteq[s]\setminus S_u}
(-q)^{|T|}
m^{|U(S_u\cup T)|-|S_u|-|T|}
q^{b-|U(S_u\cup T)|}.
\tag{6a}
\]
To verify this, fix \(u\). A surviving row in \(S_u\) contributes its Gauss factor and \(m^{-1}\). Any other row contributes either one if absent or \(G(0)/m=-1/m=1-q/m\) if present. Expand those latter factors by the subsets \(T\), then use
\[
\sum_{J\supseteq U(S_u\cup T)}m^{|J|}
=m^{|U(S_u\cup T)|}q^{b-|U(S_u\cup T)|}.
\]
All powers with negative exponents have odd base \(m\) and are valid at precision \(\nu\). This proves the \(\delta2^s\) bound and hence (1). Each summand of (6a) has exact binary valuation
\[
\sum_{j\in S_u}s_2(u_j)
+h\bigl(|T|+b-|U(S_u\cup T)|\bigr).
\tag{6b}
\]
It can be dropped if this is at least \(\nu\). This is a valid termwise pruning rule; obtaining a smaller running time also requires a priced way to generate the retained pairs \((u,T)\). When \(h\ge\nu\), the only possibly surviving pairs have \(T=\varnothing\) and \(U(S_u)=[b]\), besides the same empty-coordinate convention when \(b=0\).

## An exact face aggregation when the map is onto

Suppose \(A\) has row rank \(s\), with every nonzero Smith invariant coprime to \(m\). This is a sufficient onto certificate, including \(m=1\). Every face map is then onto its surviving rows, so
\[
S_J=\psi(a_0)(-1)^{r_J}(q-1)^{|J|-r_J}.
\]
With the union-support notation above, expanding
\[
(q-1)^{|J|}
\prod_{j=1}^s\left(1-\frac q{q-1}
 \mathbf1_{\{\operatorname{supp}(v_j)\subseteq J\}}\right)
\]
and summing over \(J\) yields the exact integer formula
\[
S(P)=\psi(a_0)\sum_{T\subseteq[s]}
(-q)^{|T|}(q-1)^{|U(T)|-|T|}q^{b-|U(T)|}.
\tag{6}
\]
The row-rank hypothesis implies \(|U(T)|\ge|T|\). Thus no negative exponent occurs in (6), and all terms have degree at most \(b\) in \(q\). Union supports and integer powers give bit cost \(2^s\operatorname{poly}(h,b,s,\log(D+1))\). This aggregates the affine faces without visiting \(2^b\) of them.

## What must be constructed for the factoring target

For an exact phase satisfying \(S(P)=2^{g+r_0}\sigma(N)\), the sufficient precision remains \(\nu=g+r_0+2n\), \(n=\lceil\log_2(N+1)\rceil\). The least residue then recovers \(\sigma(N)\) by an exact shift. A sufficient condition for (1) to meet the target, with phase construction and recovery charged, is
\[
\min(b,s)+\log\delta+
\log\!\bigl(h+s+b+\nu+\log(D+1)+2\bigr)=O(Q_N),
\quad Q_N=(\log N)^{1/4}(\log\log N)^{3/4}.
\tag{7}
\]
Formula (6) instead requires \(s=O(Q_N)\) and polynomial factors within the same budget. Neither condition follows from the existence of a sparse phase. In particular (3) gives \(\delta\ge(q-1)^{s-\operatorname{rank}A}\). A large row-rank deficit must be paid even when the matrix and each Gauss term are cheap.

The onto subclass also has a concrete limitation for the current schoolbook phase. Expand the right side of (6), apart from its sign, as \(\sum_{\ell=0}^b c_\ell q^\ell\). Its coefficient absolute sums are at most \(C=2^{s+b}\). If there are at least two nonzero coefficients and \(q>2C+1\), let \(\ell_0<\ell_1\) be the least and greatest occupied exponents. The integer \(L=S/q^{\ell_0}\), up to sign, has \(v_2(L)=v_2(c_{\ell_0})\le\log_2 C\); the higher terms are multiples of \(q\). Its leading term dominates the lower ones and gives \(|L|\ge q/2\). Hence the odd part of \(S\) is at least \(q/(2C)\). If \(h>s+b+2n+1\), this exceeds \(2^{2n}\), contradicting \(S=2^{g+r_0}\sigma(N)\). Only one coefficient can then survive, forcing the odd part of \(\sigma(N)\) to be at most \(C\).

For the reviewed packing \(h=\lceil M/b\rceil\), \(M=O(n^2)\), the support theorem gives \(hs\ge n^2/3\). If \(s=O(Q_N)\), then \(h\ge n^2/(3s)\) and \(b\le M/(h-1)=O(s)\) for large \(n\). Thus the preceding size condition holds. Inputs with odd part of \(\sigma(N)\) of size \(2^{\Omega(n)}\) fail this onto certificate; for instance, distinct primes \(p,q\equiv1\bmod4\) give odd part \((p+1)(q+1)/4>N/4\). This argument concerns (6) on that exact phase. It does not apply to the finite-index Gauss terms in (2), other encodings, or compact sums over many characters.

## Sparsity forced by one rank-two gate derivative

For the exact schoolbook phase, a stronger estimate rules out (7) even when \(\delta>1\). Every trace representative under an invertible binary affine packing has
\[
s\ge h/12,\qquad s\ge n/6,
\tag{8}
\]
where \(s\) counts nonconstant monomials only.

First reduce every exponent canonically modulo the relations \(X_i^q=X_i\). The canonical trace polynomial of the Boolean cubic phase has total binary exponent weight at most three in each monomial. Frobenius rotation preserves that weight, so all terms of greater weight in a trace representative have trace zero as a group and can be discarded. This leaves at most \(s\) nonconstant monomials of weight at most three. Removing a constant does not affect periods or derivatives. These are the same canonical-representation facts used in the [support and period bound](affine-quadratic-conditioning-of-multiplication-phases.md).

Toggle the multiplier of one schoolbook AND gate. In packed coordinates this is a translation \(X\mapsto X+a\). The derivative of the trace phase is the gate equation \(w_o+x_i y_j\), whose polar bilinear form has binary rank two. Each retained monomial is a product of at most three Frobenius coordinate factors \(X_k^{2^t}\). Translation replaces each factor by itself plus a constant. After cancellation of the cubic term, at most three quadratic trace monomials remain per original term. Their polar form can therefore be written using at most \(3s\) quadratic trace monomials.

Using the nondegenerate coordinate trace pairing, view this polar form as a block binary-linear operator on \(\mathbb F_q^b\). A term \(\operatorname{Tr}(cX_i^{2^u}X_j^{2^v})\), after a common Frobenius rotation, contributes at most two Frobenius terms to any block, including a diagonal block. Some block \(L:\mathbb F_q\to\mathbb F_q\) is nonzero. Its rank is at most two, since it is obtained from the full polar operator by an injection and a projection. Its unique linearized polynomial has at most \(6s\) nonzero coefficients.

Here is the rank-support estimate for that polynomial. Write
\[
L(Z)=\sum_{t=0}^{h-1}c_tZ^{2^t},\qquad
D_{ij}=c_{j-i\bmod h}^{\,2^i}.
\]
The Dickson matrix \(D\) has the same rank over \(\mathbb F_q\) as \(L\) has over \(\mathbb F_2\). To see this directly, multiply \(D\) by the Moore matrix \((e_j^{2^i})_{i,j}\) of a binary basis. The result is the Moore matrix \((L(e_j)^{2^i})_{i,j}\). The first matrix is invertible: a dependence of its rows would give a nonzero linearized polynomial of degree at most \(2^{h-1}\) vanishing on the entire field. The rank of the second matrix is the binary dimension of the span of the \(L(e_j)\); select a basis of that span and use the same root bound on its first rows. This also proves the usual identity in [Wu–Liu, Proposition 4.3](https://arxiv.org/pdf/1211.5475#page=11).

Because \(L\ne0\), cyclic rotation of its coefficients makes every column of \(D\) nonzero. Every row has at most \(6s\) nonzero entries. The union of the supports of a row basis must cover all columns, since every other row is a linear combination of that basis. Thus
\[
h\le6s\operatorname{rank}D\le12s.
\]
The previously proved support bound \(hs\ge n^2/3\) also counts only nonconstant terms. Combining it with \(h\le12s\) gives \(s^2\ge n^2/36\), proving (8).

Now suppose the finite-index parameter budget (7) held for this phase. Since \(Q_N=o(n)\), (8) forces \(b=O(Q_N)\). For the reviewed packing, \(bh\ge M\ge n^2\), so \(h\ge n^2/b\). For large \(n\), (3) then implies
\[
\log_2\delta\ge(s-b)\log_2(2^h-1)
\ge(s-b)(h-1)=\Omega(n^3/Q_N),
\]
contradicting (7). Thus no trace-equivalent sparsification of this exact schoolbook phase under invertible binary affine packing can satisfy the small-index parameter budget. This is a statement about that encoding and the explicit enumeration parameters. It does not exclude compact or pruned evaluation without listing all annihilator elements, nonlinear encodings, or other factoring methods.

The positive operation now available is (1), with polynomial precision cost proved above. Applying it at the target requires a different exact encoding or a paid compression of the large character aggregate. The all-input \(L_N[1/4,O(1)]\) factoring goal is not established.
