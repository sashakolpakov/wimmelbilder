# A local tensor test for factoring from cyclotomic multiples

Let \(N\) be a positive composite integer, let \(j\ge1\), and let \(E\) be a positive integer given in binary. Suppose some prime divisor \(p\) of \(N\) satisfies \(\Phi_j(p)\mid E\). There is a classical randomized algorithm returning a verified proper divisor of \(N\) in expected bit cost polynomial in \(j,\log N,\log(2E)\). Both the integer \(j\) and its number of prime factors may vary. The algorithm uses no hypothesis on zeros of number-field zeta functions. The proof gives a local polynomial identity that can be evaluated over the original composite ring. A second result derives public candidate multiples from a dense scalar-shift identity, including identities whose exponents sum to zero.

Bach and Shallit's Theorem 4 gives a general cyclotomic-multiple reduction under ERH. Their discussion of local constructions on p. 215 treats indices with at most two distinct prime divisors. The construction below checks a product identity on a multidimensional array of finite-field evaluations without constructing those evaluations over the unknown primes. For related finite-field torus structure see Rubin and Silverberg, Definition 2.4 and Remark 2.5. Źrałek's Theorem 5.5 gives a deterministic result under a specified defining-polynomial and smoothness hypothesis. [Bach and Shallit, *Factoring with Cyclotomic Polynomials*, pp. 214–215](https://www.ams.org/journals/mcom/1989-52-185/S0025-5718-1989-0947467-1/S0025-5718-1989-0947467-1.pdf#page=14) · [Rubin and Silverberg, *Algebraic tori in cryptography*](https://www.math.uci.edu/~asilverb/bibliography/tori.pdf#page=4) · [Źrałek, *A deterministic version of Pollard's p−1 algorithm*](https://arxiv.org/pdf/0707.4102#page=11)

## 1. The computation over the input ring

Handle an even input and an exact proper power by division or integer root extraction. On a composite that remains there are at least two distinct odd prime divisors. Test for proper prime divisors through \(2j^2+2\) by trial division. Write \(R=\mathbb Z/N\mathbb Z\). Each trial first makes the ordinary scalar exponent test described below. For \(j=1\) that test suffices. For \(j>1\), factor the numerical index by trial division, set \(r=\operatorname{rad}(j)\), \(e=j/r\), and list the distinct primes \(l_1,\ldots,l_k\) in \(r\).

Choose a uniform monic polynomial of degree \(e\) over \(R\) and let \(D\) be its quotient algebra. Independently for each \(i\), choose a uniform monic polynomial of degree \(l_i\) over \(D\) and let \(B_i\) be its quotient over \(D\). Form
\[
 A=\bigotimes_{i=1}^k B_i,\qquad C=\bigotimes_{i=1}^k (B_i\otimes_D B_i),
\]
where all tensor products are over the common \(D\). Their free \(R\)-ranks are \(j\) and \(er^2\le j^2\). For each \(\epsilon\in\{0,1\}^k\), let \(\iota_\epsilon:A\to C\) insert the \(i\)-th factor into copy \(\epsilon_i\) of \(B_i\). Draw \(z\) with independent uniform \(R\)-coordinates in the monomial basis of \(A\). Set \(v=z^E\) and compute
\[
 W=\prod_{|\epsilon|\text{ even}}\iota_\epsilon(v)-
   \prod_{|\epsilon|\text{ odd}}\iota_\epsilon(v)\quad\in C .
\]
Take the gcd of \(N\) and **all** the \(R\)-coefficients of \(W\). Return a proper divisor when obtained. Multiplication with the monic defining relations, binary powering, at most \(2^k\le j\) insertions and two products all cost polynomially many bit operations. Rejection sampling from a binary interval gives exact uniform coefficients.

The scalar test draws a uniform residue, returning its gcd with \(N\) if proper, or redrawing if necessary to obtain a unit \(a\). For \(E=2^v u\) with \(u\) odd, check the gcds of \(a^{2^i u}-1\) with \(N\) for \(0\le i\le v\). Suppose one prime \(p_0\mid N\) satisfies \(p_0-1\mid E\). If another prime \(q\mid N\) has \(q-1\nmid E\), at least half the units at \(q\) fail the final equality, whereas it holds at \(p_0\). If all primes are covered, at two distinct odd primes the exponents of 2 in the orders of their independent local units are independent random variables, each with largest atom at most \(1/2\). A difference between the two exponents gives a proper gcd at the earlier index. These arguments use reductions modulo primes only and apply in the presence of prime powers. Thus if this case arises a single ordinary trial succeeds with probability at least \(1/2\). The expected time to sample a unit is polynomial, for example \(N/\varphi(N)\le1+\log_2 N\) by ordering the distinct primes.

## 2. Why the identity separates two primes

At a distinguished \(p\) require the base polynomial to be irreducible over \(\mathbb F_p\) and the \(i\)-th polynomial to be irreducible over the resulting \(\mathbb F_{p^e}\) for every \(i\). Each uniformly chosen monic degree-\(n\) polynomial here is irreducible with probability at least \(1/(2n)\). For \(n\ge2\) this follows by removing the proper subfields from a field of size \(P^n\) and dividing the remaining count by \(nP^n\). Their union has size at most \(\sum_{h\le n/2}P^h\le P^n/2\) for the large characteristics retained here. Degree one is automatic. Hence the required event has probability at least \(1/(2^{k+1}j)\).

Put \(Q=p^e\). On this event \(A_p=\mathbb F_{Q^r}\) since the \(l_i\) are pairwise coprime. The subalgebra omitting \(B_i\) is its subfield of size \(Q^{r/l_i}\). In the cyclic group \(A_p^\times\) the product of their unit groups has order
\[
 \operatorname{lcm}_{i}(Q^{r/l_i}-1)=(Q^r-1)/\Phi_r(Q).
\]
Indeed multiplicative inclusion and exclusion for an integer lcm uses the gcd on each nonempty subset. Here those gcds are \(Q^{r/\prod_{i\in S}l_i}-1\), giving the identity by the cyclotomic product formula. Also \(\Phi_r(X^e)=\Phi_j(X)\). A root whose \(e\)-th power has order \(r\) has order exactly \(er\), since every prime dividing \(e\) divides \(r\). Thus the subgroup has index \(\Phi_j(p)\), and every nonzero \(v=z^E\) is a product of units, each omitting one tensor factor. For a unit omitting factor \(i\), the two maps indexed by corners differing only in bit \(i\) agree. Pairing these corners gives equal even and odd products for that unit. Multiplying the identities gives \(W_p=0\). When \(z_p=0\), both products vanish as well.

It remains to consider the case in which every \(q\mid N\) satisfies \(q-1\nmid E\), since the ordinary test covers all other cases. Fix any prime \(q\mid N\) distinct from \(p\). Require a ground-field root of the base polynomial at \(q\). In this specialization require two distinct ground-field roots of each \(B_i\) polynomial. These are proof events only. For a random monic degree-\(n\) polynomial over \(\mathbb F_q\), the number \(U\) of distinct rational roots satisfies \(\mathbb E(U)_a=(q)_a/q^a\) for \(a\le n\), where \((x)_a\) denotes a falling factorial. The expectation is zero for \(a>n\). This follows by prescribing distinct roots and counting the monic multiples of their product. The probability of a root is at least \(1/2\) for \(n\ge1\) by the second-moment inequality. For \(n\ge2\),
\[
 \mathbb E (U)_2=1-1/q,\qquad
 \mathbb E[(U)_2^2]=\mathbb E[(U)_4+4(U)_3+2(U)_2]\le7.
\]
Thus the probability of two roots is at least \(1/28\). Fix any base root when it exists. Specialization sends each independent uniform coefficient in \(D_q\) to a uniform scalar, giving a joint probability at least \((1/2)28^{-k}\).

Select two roots in each axis. Evaluation of \(z\) on the resulting \(2^k\) grid points is a uniform vector in \(\mathbb F_q^{2^k}\) by univariate interpolation on each axis and tensoring. All coordinates are nonzero with probability at least \(1-2^k/q\ge1/2\). Conditional on this, their \(E\)-th powers are independent uniform members of a subgroup of order \((q-1)/\gcd(E,q-1)\ge2\). Fixing all but one entry shows that the two products differ with probability at least \(1/2\). This disagreement is one evaluation of \(W_q\), obtained by evaluating the two copies of each axis at its two chosen roots. At least one coefficient of \(W\) survives modulo \(q\).

The draws reduce independently at \(p,q\) by the Chinese remainder theorem, including the coordinates used for the defining polynomials. The two required local events therefore hold with probability at least \(1/(2^{k+4}28^k j)\), which is inverse polynomial in \(j\). The gcd then contains \(p\) and omits \(q\). Independent trials give the asserted expected cost. When the promise holds on one candidate in a finite list, run one trial on every candidate per round and verify all outputs. A false candidate cannot hold up the search.

### The exact kernel in the field case

Suppose the irreducibilities at \(p\) hold. For \(v\in A_p^\times\), the identity \(W_p(v)=0\) characterizes the product of the omitted subfields' unit groups. To see necessity, evaluate both copies of each \(B_i\) in \(A_p\). Use the identity on its first copy and \(x\mapsto x^{p^{j/l_i}}\) on its second. These embeddings agree on \(D_p\). The named power fixes each of the other axis fields pointwise. Thus each corner sends \(v\) to the composition of exactly its selected Frobenius powers applied to \(v\). The ratio of the products at even and odd corners is \(v^{\prod_i(1-p^{j/l_i})}\). Write \(n=p^j-1\) and \(b_i=p^{j/l_i}-1\). Then
\[
              \gcd(n,\prod_i b_i)=\operatorname{lcm}_i b_i=n/\Phi_j(p).
\]
For a prime dividing at most one \(b_i\) the first equality follows from \(b_i\mid n\). For a prime \(w\) dividing at least two, select one of these \(i\) with \(l_i\ne w\). The geometric sum \(n/b_i\) reduces to \(l_i\) modulo \(w\), so this \(b_i\) contains the full \(w\)-part of \(n\). This proves necessity, and the pairing argument already gives sufficiency. In particular, for a uniform nonzero field input \(z\) the probability of passing the tensor identity on \(z^E\) is exactly \(\gcd(E,\Phi_j(p))/\Phi_j(p)\). This also quantifies a possible source of false positives when applying the test at another prime.

## 3. An application to scalar shifts with cancelling exponents

Consider a monic polynomial of degree \(d\) over \(R\), publicly specified elements \(u_1,\ldots,u_s,c\) in its quotient algebra, and signed binary integers \(a_i\). Draw \(t\) uniformly in \(R\) after fixing all those data. A local witness consists of a prime \(p\mid N\) and an irreducible component where \(c\ne0\), all \(t+u_i\ne0\), and
\[
                  \prod_i(t+u_i)^{a_i}=c .
\]
Assume the probability that such a witness exists, **with a nonzero orbit polynomial as defined below**, is at least a given \(\delta>0\). Put \(\lambda=\delta/(d\lceil\log_2 N\rceil)\). There is a fixed prime and component with local density at least \(\lambda\), since there are at most \(d\lceil\log_2 N\rceil\) choices. Trial division through \(\lceil(2sd/\lambda)^2\rceil+2\) handles a small witnessing prime. This promise refers to the local equation on its nonzero domain. An identity obtained solely by cancelling two equal field elements with opposite exponents does not meet it.

In the witnessing field group the images of \(u_i\) into Frobenius orbits. Write \(u_i=\zeta_O^{p^{h_i}}\) for \(i\in O\), where \(f_O=[\mathbb F_p(\zeta_O):\mathbb F_p]\le d\) and \(0\le h_i<f_O\). Set \(B_O(X)=\sum_{i\in O}a_i X^{h_i}\), combining equal powers over the integers. Let \(H\) be the product, inside the component field's multiplicative group, of the subgroups \((\mathbb F_{p^{f_O}}^\times)^{B_O(p)}\). The character estimate for the scalar line gives
\[
 \lambda\le |H|^{-1}+(sd-1)/\sqrt p .
\]
To see this, apply character orthogonality to the displayed equation. At each orbit the character on the representative field has exponent \(B_O(p)\). The principal contributions are precisely the characters annihilating \(H\), with total modulus at most \(1/|H|\) after averaging. For every remaining character use the degree-one coefficient estimate for a polynomial Dirichlet character modulo the product of the distinct minimal polynomials. Its modulus has degree at most \(sd\), so the normalized bound is \((sd-1)/\sqrt p\). The pole shifts contribute zero on extending characters by zero. [Katz, *On a question of Keating and Rudnick*, Lemmas 1.1 and 2.2](https://web.math.princeton.edu/~nmk/dirichlet28.pdf)

Writing \(m=|H|\), we have \(m\le 2/\lambda\) after the trial threshold and
\[
                         p^{f_O}-1\mid m B_O(p)
\]
for every orbit. Use an orbit with \(B_O\ne0\). As \(\deg B_O<f_O\), some divisor \(j\mid f_O\) satisfies \(\Phi_j\nmid B_O\) over \(\mathbb Q[X]\). The integer \(R_O=\operatorname{Res}(\Phi_j,B_O)\) is nonzero. There are integer polynomials expressing this resultant as a combination of its two input polynomials, including the case of a nonzero constant \(B_O\). Evaluating at \(p\) and multiplying by \(m\) gives
\[
                      \Phi_j(p)\mid mR_O .
\]
No local field or orbit must be found. Assign each input term either to an unused slot or to an exponent \(0,\ldots,d-1\), enumerate the resulting at most \((d+1)^s\) polynomials, and test \(1\le j\le d\). Skip zero resultants. For every other one submit \(E=\lceil2/\lambda\rceil!\,|\operatorname{Res}(\Phi_j,B)|\) to the algorithm in Sections 1–2. One candidate meets the promise. Determinants of polynomial-size integer matrices compute these resultants with bit cost polynomial in \(d,s\) and the bit lengths of the \(a_i\), by the Sylvester matrix and Hadamard's inequality. Cyclotomic coefficients also have polynomial bit length in \(d\), for instance by the elementary symmetric coefficient bounds for unit-modulus roots. The complete expected cost is \((d+1)^s\) times a polynomial in \(d,s,\delta^{-1},\log N\) and the input bit length. The argument also covers \(B_O(p)=0\) as an integer when \(B_O\ne0\) as a polynomial.

For example, in a quadratic component \(\eta=\xi^p\) with \(\xi\notin\mathbb F_p\), the two powers \((t+\xi)^{p+1}\) and \((t+\eta)^{p+1}\) are equal on every scalar shift. The combined exponent sum is zero. Up to sign the orbit polynomial is \((p+1)(1-X)\); its value at \(-1\) supplies \(2(p+1)\) as the index-two resultant. This example illustrates extraction given the exponents. Choosing those exponents from an unknown \(p\) is a separate input requirement.

### Detecting formal identity components over the composite ring

There is an observable sufficient condition for the local promise. Require \(c\) to be a unit, form the cleared difference
\[
 V_t=\prod_{a_i>0}(t+u_i)^{a_i}-c\prod_{a_i<0}(t+u_i)^{-a_i},
\]
and suppose \(\gcd(N,\operatorname{Res}(F,V_t))\) is a **proper** divisor with probability at least \(\eta\). This can be a hypothesis on an experiment whose descriptor is available but whose resultant readings are unavailable. The following computation uses only the descriptor. It either returns a proper factor directly or permits the preceding candidate algorithm with \(\delta=\eta/2\).

Test primes through \(d\) and through \(2sd\lceil\log_2N\rceil/\eta+2\). Compute monic gcds over \(R\) by Euclidean division. Whenever a nonzero leading coefficient is a nonunit, its gcd with \(N\) is a proper divisor. Otherwise the Euclidean divisions are valid in \(R\), provide Bézout identities, and give the same monic gcds after reduction modulo every prime dividing \(N\). Form \(F_0=F/\gcd(F,F')\). It divides \(F\) over \(R\); modulo each prime it is the radical since \(p>d\). Starting with \(F_0\), split each monic piece by its gcd with \(u_i-u_h\) for each pair of labels, and with \(c-1\). Keep every positive-degree factor and exact monic quotient. The sum of piece degrees stays at most \(d\). The work is polynomial in \(s,d\) and the input size. The procedure also applies when a divisor of \(N\) is repeated.

On each final piece \(G\), any pair of labels agrees **over** \(R[X]/G\), or differs on every residue-field component at every native prime. Indeed the factor dividing the gcd carries the exact equality over \(R\), and squarefreeness of the native radical makes the complementary factor disjoint at each prime. The same conclusion holds for the test \(c=1\). Combine exponents of equal labels over each \(G\). If every combined exponent is zero and \(c=1\) on one piece, \(G\) divides both \(F\) and \(V_t\) for every \(t\), even at a pole. Their resultant is then zero in \(R\). This contradicts the positive proper-gcd probability. When all exponents vanish and \(c\ne1\) on a piece, a nonzero-domain local equality there is impossible. Otherwise any nonzero combined exponent gives a formally nonzero orbit polynomial: distinct field elements in the same orbit occupy distinct Frobenius positions. Thus every proper-gcd event supplies a meaningful local witness unless some \(t+u_i\) vanishes in a native component. The latter probability is at most \(sd\sum_{p\mid N}1/p\le\eta/2\) after the trial cutoff. This proves the claim. If a proper gcd is already available as a numerical observable it can of course be returned immediately; the reduction quantifies the arithmetic information in the written descriptor and its success promise.

### Recovering orbit exponents from public polynomials

In a general monogenic algebra one can reduce the cost of enumerating exponents to \((d+1)^{\min(s,d)}\) times a polynomial in the preceding parameters. First construct \(F_0\) and the equality pieces just described. For each possible representative \(u\), form the monic polynomial
\[
                     P_u(Z)=\operatorname{Res}_Y(F_0(Y),Z-u(Y)).
\]
Its degree is \(\deg F_0\le d\). On each equality piece combine equal labels and their exponents, and refine the piece by monic gcds with \(P_u(u_i(X))\). Keep the labels where this vanishes. On every final piece they are pairwise distinct in each residue field and all are roots of a degree-at-most-\(d\) monic polynomial. Thus at most \(d\) labels survive. For an actual root \(x\) of \(F_0\bmod p\), every Frobenius conjugate of \(u(x)\) occurs among the roots of \(P_u\bmod p\). Enumerating a position or absence for each surviving label therefore includes the required assignment. Each representative uses at most \(d\) nonempty pieces at any stage, and extraneous roots of \(P_u\) are handled by the absence choice.

For the frequently used algebra \(F=X^r-1\), there is a **polynomial** cost in the numerical degree \(r\) and the number \(s\) of named labels, even when both grow. Trial division deals with primes dividing \(r\). Enumerate the units \(h\) modulo \(r\), with the case \(r=1\) handled directly in the base ring. For each representative \(u\), compute the list
\[
                   u\!\left(X^{h^t\bmod r}\right),\qquad 0\le t<r
\]
in the quotient by \(F\). For this one pair \((h,u)\), refine the monic pieces by comparing each named label with each list entry using the same gcd construction. In a final piece, assign each label its **first** matching position, or omit it if none matches. Form the resulting orbit polynomial and test its nonzero resultants against \(\Phi_j\) for \(1\le j\le r\). All computations are polynomial in \(r,s\) and the bit lengths of the input, apart from the already priced numerical density guard. Indeed, independent refinements for different pairs can start afresh, and the sum of the degrees of the parts in any one refinement is at most \(r\).

At the witnessing prime choose \(h=p\bmod r\). If \(x^r=1\), rational-coefficient specialization gives \(u(x^{h^t})=u(x)^{p^t}\). The first matching position is in the first full orbit and has index less than its field degree; the list includes all these positions. This proves that the public computation constructs the correct combined orbit polynomial in one of the pieces. In particular, a cleared scalar-shift test with unit target in this algebra that has a proper-gcd probability of at least \(\eta\) supplies a verified factor in expected time polynomial in \(r,s,\eta^{-1}\) and the input bit lengths, even if its signed exponents sum to zero. An AKS compositeness witness is a failure of a polynomial identity. It supplies the density premise here only if a proper resultant gcd has separately been established.

## 4. The all-input complexity question

One explicit public family is \(E_B=\prod_{t=1}^B(N^{jt}-1)\), of bit length \(O(jB^2\log N)\). For a semiprime \(N=pq\), suppose \(q\) is a unit modulo \(\Phi_j(p)\) and, at each prime-power divisor \(l^a\Vert\Phi_j(p)\), its multiplicative order modulo \(l^a\) is at most \(B\). Then \(p^j\equiv1\pmod {l^a}\), so one factor \(N^{jt}-1\) contains \(l^a\). Hence \(\Phi_j(p)\mid E_B\). The construction uses \(N,j,B\) alone and admits a direct cost bound on that arithmetic class.

A more general public construction uses an explicitly listed bivariate polynomial \(G\in\mathbb Z[X,Y]\) of numerical degrees within budget. Let \(v=\deg_Y G\), put \(A_N(X)=X^v G(X,N/X)\), and compute
\[
                         E_G=|\operatorname{Res}_X(\Phi_j,A_N)|.
\]
If \(E_G>0\) and \(G(p,N/p)\equiv0\pmod{\Phi_j(p)}\), the integer resultant identity gives \(\Phi_j(p)\mid E_G\). More generally one can multiply the nonzero resultants of a written family when its congruences cover the prime-power divisors of \(\Phi_j(p)\) separately. Numerical degrees, list size and coefficient bit lengths pay for all these determinants. This permits arbitrary low-degree relations between the two factors on specified input classes. An equation in \(XY=N\) alone gives no additional local information: for \(G(X,Y)=D(XY)\) the construction just returns \(|D(N)|^{\varphi(j)}\), since the constant coefficient of \(\Phi_j\) has modulus one.

For \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), all costs of the first theorem fit \(\exp(O(Q_N))\) when \(j\) and the bit length of \(E\) fit that budget. For scalar shifts, charge \(1/\delta\) and all written data. Direct enumeration adds \((d+1)^s\), the monogenic refinement reduces this to \((d+1)^{\min(s,d)}\), and for \(X^r-1\) the orbit search has only polynomial cost in \(r,s\). Neither the order condition on \(q\) nor the scalar-shift density has been established on every composite input. An all-input factoring algorithm at this bound requires acquisition of a qualifying multiple or another separation test with a proved all-input success probability.

## 5. Reproducible degree-30 and degree-12 checks

At \(j=30\), take \(N=2{,}147{,}483{,}662{,}032{,}385{,}529=1{,}000{,}000{,}007\cdot2{,}147{,}483{,}647\). Both primes exceed the trial cutoff. The 379-bit supplied exponent in the large fixture is coprime to \(N\) and to both prime predecessors. The base-2 scalar test returned 1. The gcd of all 900 tensor coefficients was \(1{,}000{,}000{,}007\). All coefficients vanished at that prime; independent evaluation on the split grid at the other prime found 240 disagreements. The same test gave a proper factor on the modulus with the first prime squared. The declared test factors were used to construct this exponent and choose defining polynomials with the desired local behavior. Extraction took only the composite modulus, exponent, polynomials and element coordinates.

For the same large modulus and exponent, a separately capped stream of 70 pseudorandom native choices returned gcd 1 in every trial. At modulus \(799\) a separate unconditioned stream found 17 on draw 16, with its own supplied exponent. These runs do not estimate success across integers. With nontrivial base degree \(e=2\), a local PARI check at \(j=12\) tested the kernel on representatives of all 2,353 cosets at \(p=7\). All 56,472 comparisons agreed with the kernel formula. The programs and their recorded outputs are in the publication checkout under `code/cyclotomic_tensor_checks/`. To rerun the large extraction after changing to that directory, use

```sh
python3 check_cyclotomic_tensor_cube_j30_20261212.py --extract check_large_cyclotomic_tensor_cube_j30_20261212.json
```
