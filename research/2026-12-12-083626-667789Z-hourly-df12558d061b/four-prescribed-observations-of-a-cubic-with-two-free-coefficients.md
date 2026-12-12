# Four prescribed observations of a cubic with two free coefficients

For uniform \(A,B\bmod N\), let \(f(x)=x^3+Ax+B\). One observation chooses a uniform address \(x\) and two independent uniform units \(U,V\). It returns \(f(x)U^2\bmod p^e\) where \(p\nmid f(x)\) and \(V\bmod p^e\) where \(p\mid f(x)\), for all \(p^e\parallel N\). Computing \(\gcd(f(x)^L,N)\), \(L=\lceil\log_2(N+1)\rceil\), separates the two coprime blocks without factoring \(N\).

For any odd \(N>1\), any \(1\le k\le4\) and any \(k\) prescribed output units \(r_i\), the conditional law of \(A,B\), all \(k\) independent hidden addresses and all their scramblers has an exact randomized sampler of polynomial expected bit cost in \(L\). Independence here describes the experiment before conditioning. The fourth observation uses a random change of both coordinates of the Weierstrass equation. Factors of three and higher powers of every small prime are included.

## Small primes and their higher digits

Trial-divide \(N\) up to \(H=1024(L+1)\) and retain the full power of every prime found. For each such \(p^e\), enumerate \(A,B\bmod p\). Give each pair weight
\[
       \prod_{i=1}^{k}\sum_{x\bmod p}
                         (1+\chi_p(r_i)\chi_p(x^3+Ax+B)),       \tag{1}
\]
where the field character has value zero at zero. For fixed \(x\), the summand is the output probability relative to uniform on units: a matching nonzero sign gives two, the opposite sign gives zero, and a zero field value gives one. Thus (1) is proportional to the likelihood after averaging the independent addresses. It has a positive summand in the coefficient enumeration, since \(f(x)=x^3\) has character sum zero. Draw a pair with these weights, then draw each \(x_i\bmod p\) independently with its displayed individual weight. Fill all higher coefficient and address digits independently uniformly. The likelihood depends only on their reductions modulo \(p\), including at \(p=3\).

For a unit \(f(x_i)\), draw \(U_i\) uniformly among the two roots of \(r_i/f(x_i)\) modulo \(p^e\), and \(V_i\) uniformly on units. For a nonunit \(f(x_i)\), assign \(V_i=r_i\) and draw a uniform \(U_i\). The known prime permits a randomized nonresidue search, Tonelli–Shanks and Hensel lifting in expected polynomial bit time. All small-component work is polynomial in \(L\). CRT independence lets us complete the rough complementary modulus, denoted below by \(M\), separately. If \(M=1\), this finishes the construction.

## A polynomial with four unrestricted coefficients

First sample the conditional experiment on \(M\) for
\[
                      g(y)=d y^3+c y^2+b y+a,
\]
where all four coefficients are initially uniform, including \(d\). We will condition \(d\) to be a unit afterward. The known interpolation term in a family with \(k\) free coefficients can be zero. Here one can also use all four coefficients when \(k<4\). We give the fixed four-address construction directly.

At each \(p\mid M\), let \(\mathcal P\) be the partition of the \(k\) indices by equality of their addresses modulo \(p\). A prescribed partition with \(j\) blocks has prior probability \((p)_j/p^k\), using the falling factorial. Conditional on the distinct residues assigned to the blocks, their \(g\)-values are independent uniform field elements by polynomial interpolation. For a block \(C\) of size \(h\), averaging over its common field value gives relative likelihood
\[
     w_p(C)=\frac1p+\left(1-\frac1p\right)2^{h-1}
              {\bf1}_{\{\chi_p(r_i)\ \text{equal for }i\in C\}}. \tag{2}
\]
A zero always gives likelihood one; a matching nonzero sign gives \(2^h\). Thus the unnormalized posterior partition probabilities are \((p)_j p^{-k}\prod_C w_p(C)\). These formulas have at most fifteen terms, a constant independent of \(p,N\).

Let a collision mean any nonsingleton block. The prior collision probability is at most \(6/p\). For every partition the local likelihood is at most \(16\), and a collision-free partition has likelihood one. Therefore its posterior collision probability satisfies
\[
                 q_p\le\frac{96/p}{1-6/p}< 100/p
                    \qquad(p>H).                              \tag{3}
\]
Across primes the flags are independent. To sample them without listing all primes dividing \(M\), draw 512 independent uniform residues modulo \(M\) and trial-factor only the gcd of their product with \(M\). Each \(p\) is proposed independently with probability \(q_p^*=1-(1-1/p)^{512}\ge 256/p\) for \(p>H\), by the first two inclusion-exclusion terms. The expected trial count is polynomial, since it is bounded, apart from \(O(L)\) repeated divisions, by \(1+\sum_{p\ {\rm proposed}}p\) of mean at most \(1+512\omega(M)\). Independently retain each proposed \(p\) with probability \(q_p/q_p^*\) computed exactly from (2). All coins here are rational.

At each retained prime, choose its partition conditional on a collision and give the blocks uniform distinct field residues. Fill all higher address digits uniformly independently. For each block choose its common \(g\)-value modulo \(p\). Mixed required signs force zero. For a common required sign choose zero with probability \(1/[1+(p-1)2^{h-1}]\) and otherwise a uniform nonzero value of that sign. Sample the field coefficients conditional on these evaluations. Specifically, start with the degree-\(<j\) interpolant and add the product of the \(j\) linear root factors times a uniform polynomial of degree \(<4-j\). A zero-dimensional space supplies the zero polynomial. Lift coefficients uniformly to \(p^e\), then complete scramblers as for (1). Even a partial higher-power address collision has imposed only conditions on the indicated field values.

On the unlisted complement \(C_0\) all \(k\) addresses are distinct at every prime base. Draw \(k\) independent uniform addresses there, rejecting until every pair difference is a unit. Acceptance is at least \(1-6L/H\) by a union bound, also under an arbitrary fixed choice of the set of retained primes. This yields exactly the posterior addresses on \(C_0\), since the collision-free likelihood is constant. Values of \(g\) at the \(k\) nodes are independent uniform on the whole ring before output conditioning: the Vandermonde denominators are units. To reverse each single desired output \(r_i\), draw a uniform \(z_0\bmod C_0\) and uniform \(U_i\) and put \(G=\gcd(z_0^L,C_0)\). Set \(g(y_i)=z_0\bmod G\) and \(g(y_i)=r_iU_i^{-2}\bmod C_0/G\), with \(V_i=r_i\bmod G\) and uniform unit on the complementary block. This is exact since both zero and nonzero field branches, after averaging the original value, give a uniform output. Finally interpolate over \(C_0\) and add the same uniform polynomial multiple described above. This spans the kernel over the entire ring: division by the monic product of the node factors and invertibility of the Vandermonde matrix give the claim. Combine the components by CRT, omitting trivial moduli.

## Returning to the depressed cubic

Reject the rough draw unless \(\gcd(d,M)=1\). At any \(p\mid M\) the joint observation likelihood is bounded by \(16\) before normalization, even after conditioning on \(d=0\), and its normalization is at least \(1-6/p\) from collision-free addresses. Therefore
\[
 \Pr(p\mid d\mid r_1,\ldots,r_k)\le\frac{16}{p(1-6/p)}
                                      \le\frac{32}{p}.
\]
The union bound puts the chance of any rejection below \(32L/H\). All retries have polynomial expected cost.

Until output conditioning, the four coefficients subject to \(d\) being a unit are a uniform unit \(d\) and three independent uniform coefficients. Use \(3^{-1}\bmod M\) and put
\[
 \begin{split}
       x_i &= d y_i+c/3,\\
       A &= d b-c^2/3,\qquad
       B=d^2a-cdb/3+2c^3/27,\\
       U_i^{\rm new}&=U_i/d,\qquad V_i^{\rm new}=V_i .
 \end{split}                                                    \tag{4}
\]
Indeed \(d^2g(y_i)=x_i^3+Ax_i+B\), and a unit \(d\) preserves the set of primes where either expression is zero. On its nonzero branches \(d^2g(y_i)(U_i/d)^2=g(y_i)U_i^2\), while the zero branches retain \(V_i\). For fixed \(d,c\) the changes \((a,b)\mapsto(A,B)\), \(y_i\mapsto x_i\), and \(U_i\mapsto U_i/d\) are bijections of their respective uniform spaces. Thus before observing the outputs the transformed objects have exactly the depressed-cubic prior independently of \(d,c\). Equation (4) preserves every individual output, so their posterior after discarding \(d,c\) is exactly the requested one. It requires division by a known unit and no extraction of roots of the leading coefficient. CRT with the small components yields the claimed full transcript.

The basis for this construction is the project's conditional sampler for a polynomial with enough free coefficients to interpolate its distinct addressed field values. The factor search here takes place only on a random gcd of bounded expected trial cost. The extra coefficient \(d\) can be integrated out because (4) preserves the observations at physical addresses. The proof supplies a fixed low-degree cubic posterior through four free addresses. Additional addresses generally impose conditions on its interpolated values; the argument does not evaluate their incidence probabilities.

## Finite controls

On \(p=5,7\), exact enumeration of all four polynomial coefficients and all four addresses compared every partition weight with (2). The runs used targets \((1,1,1,1)\) and \((1,2,3,4)\). In each case the total after the unit-leading filter was exactly \(p(p-1)\) times the corresponding sum for the depressed cubic, as the discarded pair \((c,d)\) predicts. An exhaustive change-of-variables check modulo 5 included every unit-leading cubic, address and pair of unit scramblers. An additional check on the mixed prime-power modulus 175 covered both unit and nonunit field values. These are finite arithmetic checks of the likelihood and map, independent of the large-prime cost bound.
