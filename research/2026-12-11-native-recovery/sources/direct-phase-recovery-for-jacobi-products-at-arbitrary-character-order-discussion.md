# Direct phase recovery for composite Jacobi products of arbitrary character order

Let \(N>1\) be odd, let \(m\ge2\) be coprime to \(N\), and supply \(u\bmod N\) with \(\Phi_m(u)=0\bmod N\). Write \(e_p=v_p(N)\) for the proof. At every \(p\mid N\), the image of \(u\) has exact order \(m\) since \(X^m-1\) is separable modulo \(p\). With a specified primitive \(m\)-th root \(\zeta_m\), define \(\chi_p(x)=\zeta_m^v\) when \(x^{(p-1)/m}=u^v\bmod p\). All powers of a character take value zero at zero, including its trivial power. Put
\[
 J_p(a,b)=\sum_{x\in\mathbb F_p}\chi_p^a(x)\chi_p^b(1-x),\qquad
 \Psi_m(a,b)=\prod_{p\mid N}\bigl(-J_p(a,b)\bigr)^{e_p}.
\]
For every \((a,b)\ne(0,0)\bmod m\), there is a deterministic algorithm for the exact element \(\Psi_m(a,b)\in\mathbb Z[\zeta_m]\) with bit cost polynomial in \(m\) and \(\log N\). The input root fixes all character conventions and can be checked by modular arithmetic. The algorithm uses the integer \(N\) as supplied, including its prime powers.

Van Wamelen recovers the root-of-unity factor of a finite-field Jacobi sum by prescribing its cyclotomic projections, integrality and first moment. Here a correction by the sum of all group elements makes each local augmentation one. This makes the first moment additive under products and keeps the augmentation known when the prime factors of \(N\) are hidden. [Van Wamelen, *Jacobi sums over finite fields*, Theorems 6–10 and pp. 18–19](https://www.impan.pl/shop/publication/transaction/download/product/83146#page=6)

## The normalized group-ring element

Reduce the pair to its effective character order. For \(g=\gcd(a,b,m)\), replace \((m,u,\zeta_m,a,b)\) by \((m/g,u^g,\zeta_m^g,a/g,b/g)\). This preserves the local characters being evaluated. Hence assume \(\gcd(a,b,m)=1\). For every \(d\mid m\) choose \(\zeta_d=\zeta_m^{m/d}\), use the orientation \(u_d=u^{m/d}\bmod N\) and the pair \((a,b)\bmod d\). In particular no \(d>1\) divides both exponents.

In \(R_m=\mathbb Z[X]/(X^m-1)\), write \(V_m=1+X+\dots+X^{m-1}\). For a hidden prime \(p\mid N\), let \(k_p(x)\bmod m\) be the exponent of \(\chi_p(x)\) for \(x\ne0\). The conceptual witness is
\[
  P_p(X)=-\sum_{x\in\mathbb F_p\setminus\{0,1\}}
       X^{a k_p(x)+b k_p(1-x)}
       +\frac{p-1}{m}V_m(X),\qquad
  P(X)=\prod_{p\mid N}P_p(X)^{e_p}.
\]
It satisfies \(P(1)=1\). At every \(\zeta_d\) with \(1<d\mid m\), the regular sum \(V_m(\zeta_d)\) vanishes, and \(P(\zeta_d)=\Psi_d(a,b)\) for the specified lower orientation. Evaluation at one here is a normalization. The actual signed product for the exterior pair \((0,0)\bmod m\) is \(\prod_{p\mid N} (-(p-2))^{e_p}\). That value is excluded from the theorem. For example, at a squarefree semiprime its value is \(N-2(p+q)+4\).

For an integral group-ring element \(F\), its derivative \(F'(1)\bmod m\) is well-defined since \((X^m-1)'(1)=m\). Each character exponent occurs \((p-1)/m\) times on the nonzero elements, and the exponent of \(1\) is zero. Hence
\[
  P_p'(1)\equiv (1-a-b)\frac{(p-1)(m-1)}2\pmod m .
\]
By the product rule and augmentation one, \(P'(1)\equiv\sum e_p P_p'(1)\pmod m\). For odd \(m\) this is zero. For even \(m\) it is
\[
          (1-a-b)(m-1)\frac{N-1}2\pmod m .
\]
Indeed \(p\equiv1\bmod m\) for every \(p\mid N\), and all cross terms in expanding \(N=\prod(1+(p-1))^{e_p}\) vanish modulo \(2m\). The same construction and formula apply at each \(d\mid m\), with \(d\) in place of \(m\).

## A finite candidate list at each divisor

Process \(d>1\) dividing \(m\) in increasing order. If exactly one of \(a,b\) vanishes modulo \(d\), then \(J_p(a,b)=-1\), so the answer at \(d\) is one. If both are nonzero and their sum vanishes modulo \(d\), then \(J_p(a,b)=-\chi_{p,d}^a(-1)\). This follows by summing the character over the image of \(x\mapsto x/(1-x)\). Its signed product is one for odd \(d\), and is \((-1)^{a(N-1)/d}\) for even \(d\), by the same expansion modulo \(2d\).

In the remaining case \(a,b,a+b\ne0\bmod d\), let \([z]_d\) denote the least positive representative of a nonzero residue. In \(A_d=\mathbb Z[\zeta_d]\) form the ideal
\[
 I=\prod_{\substack{t\in(\mathbb Z/d)^\times\\ {}[at]_d+[bt]_d<d}}
     (N,\zeta_d-u_d^t).
\]
At \(p\mid N\) these two-generator ideals select disjoint split coordinates with multiplicity \(e_p\). This follows by Hensel lifting the distinct roots of \(\Phi_d\). To check the sign of the inequality, at the coordinate \(\zeta_d\mapsto u_d^t\bmod p\) the reduction of \(J_p(a,b)\) is the sum of \(x^A(1-x)^B\) with \(A=[at]_d(p-1)/d\), \(B=[bt]_d(p-1)/d\). If \(A+B<p-1\), expansion and character orthogonality give zero. Since \(a+b\ne0\bmod d\), exactly one of \(t,-t\) satisfies the inequality. The identity \(J_p(a,b)\overline{J_p(a,b)}=p\), also valid when the individual nontrivial characters have smaller orders, shows that each of these valuations is one and the others are zero. Therefore \(I=\Psi_d(a,b) A_d\) and \(I\bar I=N A_d\).

Compute a generator \(v\) of \(I\) with \(v\bar v=N\) by the deterministic polarized principal ideal algorithm. The list \(\mu(A_d)v\) contains all possible generators of this polarization, since a unit of absolute value one at every embedding is a root of unity. It has \(d\) entries for even \(d\), and \(2d\) for odd \(d\). Each is explicitly available. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

## Selecting the exact phase

For each candidate at \(d\), take its value at \(\zeta_d\), all previously determined values at \(\zeta_c\) with \(1<c\mid d\), \(c<d\), and the value one at \(1\). Chinese remaindering modulo the distinct cyclotomic polynomials over \(\mathbb Q\) gives a unique polynomial of degree less than \(d\). Retain candidates with integer coefficients and the prescribed derivative modulo \(d\). The witness \(P\) constructed for order \(d\) supplies at least one.

For uniqueness let \(P_1,P_2\in R_d\) pass both tests. All their values at \(d\)-th roots of unity have absolute value one or \(\sqrt N\), by the degenerate cases and the polarizations above. In particular each \(P_i\) is invertible in \(\mathbb Q[C_d]\). Its multiplication determinant is the product of all its Fourier values. The squared absolute value of this nonzero integer is a power of \(N\), so it is coprime to \(d\). The adjugate formula now makes the coefficients of \(W=P_2/P_1\) integral locally at each prime dividing \(d\). Every Fourier value of \(W\) is a root of unity, since the candidates at the top component differ by a root of unity and the lower components agree. Inverse Fourier transformation makes \(d\) times each rational coefficient of \(W\) an algebraic integer, hence an integer. Thus \(W\in\mathbb Z[C_d]\). Parseval gives a sum of squares of its integer coefficients equal to one. The augmentation is one, so \(W=X^j\) for some \(0\le j<d\). Since \(P_2=X^jP_1\) and \(P_1(1)=1\), equal derivatives modulo \(d\) force \(j=0\). This proves uniqueness at every step.

Factoring the numerical \(m\) by trial division lists the divisors. All their cyclotomic polynomials and the rational CRT maps have polynomially many coefficients of polynomial bit length, for example by the usual polynomial bounds for determinants in rational linear systems. Ideal operations take place in explicit cyclotomic orders of rank at most \(m\). A candidate has polynomial bit length by the polarized-generator algorithm. The recursion processes each divisor once for a fixed effective pair. Repeating for all \(m^2-1\) requested pairs still gives deterministic polynomial bit cost in \(m,\log N\). Only the proof used the individual primes \(p\).

## The period order, including the nonfaithful case

These products also give a normal integral basis and complete multiplication table of an order in a cyclic étale algebra over \(\mathbb Q\). To describe that order precisely, choose a primitive \(p\)-th root \(\zeta_p\) in the proof. Use the signed periods \(b_{p,j}=-\sum_{k_p(x)=j}\zeta_p^x\) in the degree-\(m\) subfield of \(\mathbb Q(\zeta_p)\). They are an integral basis of its maximal order. Indeed the degree-\(m\) field is totally and tamely ramified at \(p\) alone, with absolute discriminant \(p^{m-1}\). The circulant matrix of period images has absolute determinant \(p^{(m-1)/2}\) by the Gauss-sum magnitudes, proving equality of the two lattices. The periods sum to one. [Thaine, §2](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1451-21.pdf#page=3)

Form an abstract tensor product over \(\mathbb Z\) with \(e_p\) separate copies of this maximal order for each \(p\). The cyclic group of each factor permutes its basis by shifts. The subgroup of the product of these cyclic groups with total shift zero has \(m\) orbits on the pure tensor basis, indexed by the sum of the indices. Let \(b_j\) denote the orbit sum with index \(j\). These orbit sums form an integral basis for the invariant order \(\mathcal A\), with unit \(\sum_j b_j\) and cyclic action \(j\mapsto j+1\).

For the complex evaluation map which multiplies the tensor factors using the chosen \(\zeta_p\), the Fourier transform of the orbit sums is \(T_a=\prod_{p\mid N}(-G_{a,p})^{e_p}\), where \(G_{a,p}=\sum_{x\ne0}\chi_p^a(x)\zeta_p^x\). In particular \(T_0=1\). At all \(m\) complex evaluation maps of the rational invariant algebra, the coordinate rows are translates of that one row. This follows by translating the chosen embeddings independently in the tensor factors, including distinct copies at repeated primes. The discrete Fourier transform of these rows gives \(T_a T_b=C_{ab}T_{a+b}\) at the chosen map, and the corresponding relation after each translation. Use
\[
 C_{ab}=\begin{cases}
  1 & a=0\text{ or }b=0,\\
  N\epsilon^a & a,b\ne0,\ a+b=0,\\
  \Psi_m(a,b) & a,b,a+b\ne0 ,
 \end{cases}
 \qquad
 \epsilon=\begin{cases}1&m\text{ odd},\\ {}(-1)^{(N-1)/m}&m\text{ even}.\end{cases}
\]
The middle line uses \(G_{a,p}G_{-a,p}=p\chi_p^a(-1)\). Inverting the product of the Fourier transforms gives the structure constants
\[
        b_i b_j=\sum_k d_{ij}^k b_k,\qquad
        d_{ij}^k=\frac1{m^2}\sum_{a,b\bmod m}
          \zeta_m^{a(k-i)+b(k-j)}C_{ab}.
\]
The invariant ring proves integrality. The formulas require polynomially many operations in \(\mathbb Z[\zeta_m]\) and each final coefficient has magnitude at most \(N\). The circulant matrix of all evaluation maps has absolute determinant \(N^{(m-1)/2}\), since every nontrivial \(T_a\) has magnitude \(\sqrt N\).

For the field decomposition, define \(\rho(c)=\prod\chi_p(c)^{e_p}\) on \((\mathbb Z/\prod_{p\mid N}p)^\times\), and let \(h\) be its order. Galois acts on the \(m\) evaluation labels by translation through the image of \(\rho\). Thus \(\mathcal A\otimes\mathbb Q\) is a product of \(m/h\) copies of the field \(L\) fixed by \(\ker\rho\) in the cyclotomic field of that squarefree modulus. In particular, \(h=m/\gcd(m,(e_p)_{p\mid N})\). The maximal order of this étale algebra has absolute discriminant \(\prod_{p\mid N}p^{m-\gcd(m,e_p)}\) by tame ramification with inertia group of order \(m/\gcd(m,e_p)\) at \(p\). The computed order has absolute discriminant \(N^{m-1}\). For squarefree \(N\) these agree and \(h=m\), giving the full ring of integers in a field. This construction includes every prime-power multiplicity, and the multiplication table is computed before any such decomposition.

## An arbitrary supplied cyclotomic ideal

Let \(E_m=\mathbb Q(\zeta_m)\), \(O_m=\mathbb Z[\zeta_m]\). Supply a nonzero integral ideal \(\mathfrak a\subseteq O_m\) prime to \(m\) by an integer basis, and put \(Q=[O_m:\mathfrak a]\). For a prime ideal \(\mathfrak p\mid\mathfrak a\) let \(q=\mathrm N\mathfrak p\) and define \(\chi_{\mathfrak p}(x)\) by the reduction \(x^{(q-1)/m}\) in its residue field. Reduction identifies \(\mu_m\) with the corresponding subgroup of the residue field. For \((a,b)\ne(0,0)\bmod m\), the algorithm computes
\[
 \Psi_m(a,b;\mathfrak a)=\prod_{\mathfrak p^e\parallel\mathfrak a}
   \left(-\sum_{x\in O_m/\mathfrak p}\chi_{\mathfrak p}^a(x)
                      \chi_{\mathfrak p}^b(1-x)\right)^e
\]
deterministically in time polynomial in numerical \(m\) and the bit length of the ideal basis. This permits every residue degree and repeated prime ideal, including residue characteristic two when \(m\) is odd. The unit ideal gives the empty product one. The earlier prime-order ideal construction uses inverse-character exponents. Here the characters have the positive exponents just displayed. [Prime-order ideal calculation](/tmp/jacobi-characters-on-arbitrary-cyclotomic-ideals-discussion.md)

For \(d\mid m\) put \(E_d=\mathbb Q(\zeta_d)\), \(O_d=\mathbb Z[\zeta_d]\) and compute \(\mathfrak a_d=\mathrm N_{E_m/E_d}\mathfrak a\). Lattice arithmetic suffices since
\[
    \mathfrak a_d=
      \left(\prod_{\sigma\in\operatorname{Gal}(E_m/E_d)}
                     \sigma\mathfrak a\right)\cap O_d,
    \qquad [O_d:\mathfrak a_d]=Q.
\]
Indeed extension of the relative ideal norm is the product of its conjugates, and an extended ideal of \(O_d\) contracts to itself. If \(\mathfrak p\) lies over \(\mathfrak p_0\) of \(O_d\), and the relative residue degree is \(k\), then the order-\(d\) character in the large residue field is the norm lift of the one at \(\mathfrak p_0\). This follows by reducing both values using the finite-field norm. For nontrivial characters with nontrivial product, Hasse–Davenport then gives \(-J_{\mathfrak p}=(-J_{\mathfrak p_0})^k\) at order \(d\). For one trivial character both signed sums are one. For a nontrivial inverse pair the character of \(-1\) obeys the same rule since its finite-field norm is \((-1)^k\). These are exactly the exponents in the ideal norm. This also justifies the initial effective-order reduction for \(g=\gcd(a,b,m)>1\) using the norm to \(E_{m/g}\). [Van Wamelen, Theorem 4](https://www.impan.pl/shop/publication/transaction/download/product/83146#page=4), [Hasse–Davenport lifting formula, Theorem 3.1](https://kconrad.math.uconn.edu/blurbs/gradnumthy/LfunctionGaussJacobi.pdf#page=3)

At a nondegenerate step of order \(d\), write \(\sigma_t(\zeta_d)=\zeta_d^t\) and compute
\[
 I_d=\prod_{\substack{t\in(\mathbb Z/d)^\times\\ {}[at]_d+[bt]_d<d}}
                      \sigma_t^{-1}(\mathfrak a_d).
\]
Stickelberger's formula gives \(I_d=\Psi_d(a,b;\mathfrak a_d)O_d\). To see the carry convention with repeated Frobenius conjugates, take one prime of \(O_d\) over \(p\nmid d\) and set \(f=\operatorname{ord}_d(p)\). At the conjugate indexed by the orbit of \(t\) under multiplication by \(p\), the valuation is the sum of the displayed indicators over that orbit. In the digit-sum form of the theorem this is
\[
 f+\frac{s_p((p^f-1)[(a+b)t]_d/d)
          -s_p((p^f-1)[at]_d/d)-s_p((p^f-1)[bt]_d/d)}{p-1},
\]
where \(s_p\) is the base-\(p\) digit sum. Indeed \(s_p((p^f-1)[z]_d/d)/(p-1)=\sum_{j=0}^{f-1}[p^j z]_d/d\), by cyclically rotating the \(f\) digits. Substitution gives the claimed number of residues with sum strictly below \(d\). By multiplicativity this proves the formula for the entire ideal. Complementary indices \(t,-t\) show that \(I_d\bar I_d=QO_d\), using the product of all Galois conjugates of \(\mathfrak a_d\). This is the polarization for the finite generator list. [Van Wamelen, Theorem 5](https://www.impan.pl/shop/publication/transaction/download/product/83146#page=4)

Finally form the conceptual witness at each residue field using \((q-1)V_d/d\) as the correction to its negative sum. Every such field has \(q\equiv1\bmod d\). The product over primes of \(\mathfrak a_d\) has augmentation one, and its lower components are exactly the sums already computed at the relative norm ideals, by the lifting calculation. The first derivative is zero modulo odd \(d\) and equals \((1-a-b)(d-1)(Q-1)/2\bmod d\) for even \(d\). At an inverse pair the answer for even \(d\) is \((-1)^{a(Q-1)/d}\), and for odd \(d\) it is one. The determinant and derivative proof above now applies with \(Q\) throughout, since \((Q,d)=1\). The norm ideals, automorphisms, polarized ideals and rational projections all have polynomial bit length. The exterior double-trivial pair still has the separate value \(\prod_{\mathfrak p^e\parallel\mathfrak a} (-(\mathrm N\mathfrak p-2))^e\). The arbitrary-ideal output established here is the signed Jacobi product.

## The cyclic algebra attached to an arbitrary ideal

The same Fourier table, with \(Q\) and the arbitrary-ideal Jacobi products in place of \(N\) and the split products, constructs a rank-\(m\) order \(\mathcal B\) for every proper input ideal above. Here is an integral model for the table. For a residue field \(k=\mathbb F_q\) in characteristic \(p\), form the group ring of its additive group and set
\[
    B_k=\mathbb Z[(k,+)]\Big/\mathbb Z\!\sum_{x\in k}[x].
\]
The denominator is an ideal since translating the full sum leaves it fixed. Eliminating \([0]\) shows that the classes \([x]\) for \(x\ne0\) are an integral basis. The kernel of \(\chi_{\mathfrak p}\) acts by dilation. Its invariant ring has the signed orbit sums \(-\sum_{\chi_{\mathfrak p}(x)=\zeta_m^j}[x]\) as a basis, and these sum to \([0]=1\). The \(q-1\) complex evaluations of \(B_k\) correspond to the nontrivial additive characters \([x]\mapsto\zeta_p^{\operatorname{Tr}_{k/\mathbb F_p}(cx)}\), \(c\in k^\times\). Dilation by the kernel groups these evaluations into \(m\) orbits. Their restrictions to the invariant algebra are its \(m\) evaluation maps, and the Fourier values in the row at \(c=1\) are the signed Gauss sums of \(k\). All other rows are its cyclic translates.

Tensor these local invariant orders with the indicated ideal multiplicities and take invariants of the sum-zero shifts as before. The resulting orbit basis, unit and multiplication coefficients are obtained by the same inverse Fourier formula. In particular \(|\operatorname{disc}\mathcal B|=Q^{m-1}\). The rational Galois action on the \(m\) labels is given by
\[
    \rho_{\mathfrak a}(c)=\prod_{\mathfrak p^e\parallel\mathfrak a}
                           \chi_{\mathfrak p}(c)^e,
    \qquad c\in(\mathbb Z/\operatorname{rad}(Q))^\times.
\]
Indeed at characteristic \(p\) the action sends \(\zeta_p\) to \(\zeta_p^c\), simultaneously at all primes over \(p\). If \(h\) is the order of this rational character, the algebra is \(L^{m/h}\), with \(L\) its cyclic fixed field in \(\mathbb Q(\zeta_{\operatorname{rad}(Q)})\) under the kernel of the character. Its field copies and \(h\) are computable by deterministic polynomial-time decomposition of a rational étale algebra. For example, construct a primitive element by adjoining one rational algebra basis vector at a time to a running linear combination. Try successive small integer coefficients and keep a combination of maximum degree. For two elements, each pair of complex evaluations that differ on either element excludes at most one scalar coefficient, so \(1+\binom m2\) choices suffice at each step. Factoring the final degree-\(m\) polynomial over \(\mathbb Q\) gives the field factors. [Lenstra, Lenstra and Lovász, polynomial factorization](https://www.math.cmu.edu/~af1p/Teaching/AdditiveCombinatorics/LLLL.pdf), [rational Artin symbols for this character](/tmp/rational-artin-symbols-from-prime-pairs-and-cyclotomic-jacobi-products-discussion.md)

For every known rational prime \(\ell\nmid Q\), one can also obtain \(\rho_{\mathfrak a}(\ell)\) by powering one written basis element modulo \(\ell\). In the local additive group ring, Frobenius sends \([x]\) to \([\ell x]\). On the global orbit basis it follows that \(b_0^\ell=b_j\bmod\ell\), where \(\rho_{\mathfrak a}(\ell)=\zeta_m^j\). The \(m\) basis vectors remain distinct modulo \(\ell\). This applies also at primes dividing \(m\).

**A square divisor from a strict image drop.** Suppose \(Q>1\) and \(h<m\). Take the Fourier index \(h\), of additive order \(d=m/h\) modulo \(m\). The aggregate signed Gauss sum \(T_h\) for the chosen row lies in \(O_d\). Indeed it lies in \(E_d(\zeta_{\operatorname{rad}(Q)})\), and an automorphism fixing \(E_d\) acts on it by \(\rho_{\mathfrak a}(c)^{-h}=1\). The known Fourier constants give the explicit element
\[
                 T_h^d=Q\epsilon^h\prod_{j=1}^{d-2} C_{jh,h}
                   \quad\text{in }O_d .
\]
The inverse-frequency pair supplies the factor \(Q\epsilon^h\). Factor the corresponding binomial over \(E_d\) and take a linear root \(y\). All choices differ from \(T_h\) by a \(d\)-th root of unity, so \(y\bar y=Q\). For every rational \(p\mid Q\), every prime over \(p\) divides \(y^d\) by the factor \(Q\) in the formula. Hence all divide \(y\), and \(pO_d\mid(y)\) because \(p\nmid d\). Let \(b\) be the positive gcd of the integral basis coefficients of \(y\). Then \(\operatorname{rad}(Q)\mid b\) and \(b^2\mid Q\), the latter since \(Q/b^2=(y/b)\overline{(y/b)}\) is a rational algebraic integer. This computes a nontrivial square divisor of the norm in polynomial bit time, including when several rational primes occur. [A. K. Lenstra, factoring polynomials over algebraic number fields](https://ir.cwi.nl/pub/2541/2541D.pdf)

**Computing the conductor for a squarefree ideal.** Suppose \(\mathfrak a\) is squarefree as an ideal of \(O_m\). This holds, for example, for \((S,F(\zeta_m))\) with squarefree integer \(S\) prime to \(m\) and any supplied polynomial \(F\). Computing that ideal needs no root modulo \(S\). Form the intersection of all conjugates of \(\mathfrak a\). It is the product of every prime ideal over each \(p\mid Q\) once, hence equals \(\operatorname{rad}(Q)O_m\). Refine it into pairwise coprime blocks according to divisibility into every conjugate. For each conjugate \(I\), a current block \(D\) splits into \(D+I\) and \(D(D+I)^{-1}\), with unit ideals dropped. There are at most \(\varphi(m)\log_2 Q\) nonunit blocks, by the norm bound for the product of all conjugates.

For each final block compute
\[
 n_D=\sum_{\substack{1\le t<m,\ (t,m)=1\\ D\mid\sigma_t^{-1}\mathfrak a}} (m-t),
 \qquad e_D=m/\gcd(m,n_D).
\]
The ideal of \(T_1^m\) is \(\prod_D D^{n_D}\). Indeed the inverse-frequency term gives \(QO_m=\prod_t\sigma_t^{-1}\mathfrak a\), and the ideals of \(C_{j,1}\) for \(1\le j\le m-2\) contribute at a given \(t\) exactly \(m-t-1\) times by the carry formula. The Gauss transform has \(h\) distinct conjugates over \(E_m\), since Galois scales it by the image of \(\rho_{\mathfrak a}^{-1}\). Therefore \(E_m(T_1)=E_m L\). Locally at a prime of \(D\) over \(p\mid Q\), the valuation of \(T_1^m\) is \(n_D\) and \(p\nmid m\). Adjoining an \(m\)-th root of a local unit is unramified, as seen by adjoining a residue root and lifting the simple root by Hensel's lemma. After such an unramified extension the radical has ramification index precisely \(m/\gcd(m,n_D)\), by its valuation and the corresponding power of a uniformizer. The base \(E_m/\mathbb Q\) is unramified at \(p\), so \(e_D\) is the inertia order at \(p\) in \(L\). All blocks above any one \(p\) give the same order.

For each \(e\mid m\), multiply the blocks with \(e_D=e\) and contract their product to \(\mathbb Z\). Its positive generator is the squarefree integer \(n_e=\prod_{p\mid Q,\ e(p)=e}p\). These are computable integers even when the prime divisors are hidden. The field conductor is \(\prod_{e>1}n_e\) since all ramification is tame and supported on \(\operatorname{rad}(Q)\). The maximal étale order has absolute discriminant \(\prod_e n_e^{m(1-1/e)}\). If at least two of the integers \(n_e\) exceed one, a computed block already contracts to a proper divisor of \(\operatorname{rad}(Q)\). For the particular squarefree ideal \((S)\) and \(m>2\), all conjugates coincide and \(n_D=m\varphi(m)/2\) is a multiple of \(m\). Its rational character is consequently trivial. Varying the supplied polynomial \(F\) does not guarantee separation of rational primes on a given input.
