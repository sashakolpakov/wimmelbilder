# Auxiliary field power tests for null-conic parity

For odd squarefree \(N\), write \(A(N)\) for the number of nonzero null-conic orbits under signed coordinate permutations. The [orbit calculation](orbit-parity-of-the-binary-norm-count.md) gives \(D_0(N)\equiv1+4A(N)\pmod8\), with \(A(N)\) odd exactly when an odd number of primes dividing \(N\) are \(5\bmod8\). A supplied multiplicative order multiple for the base two gives an exact paid readout of this bit, with no field construction. Power-substituted finite-field equations admit explicit counts on their small-image branch, but usually perform only a permutation across a predeclared small library. The missing operation is acquiring a suitable correlated field or order multiple for every input.

## Exact order readout

Suppose a positive binary integer \(m\) satisfies \(2^m\equiv1\pmod N\). This is checkable by modular powering. Let \(t\) be the odd part of \(m\), and put
\[
 d_1=\gcd(N,2^{2t}-1),\qquad d_2=\gcd(N,2^{4t}-1),\qquad W=d_2/d_1.
\tag{1}
\]
Only modular powers of two are computed. For every \(p\mid N\), the odd part of \(\operatorname{ord}_p(2)\) divides \(t\). Squarefreeness then shows that \(W\) is the product of the primes with \(v_2(\operatorname{ord}_p(2))=2\). If \(p\equiv5\pmod8\), Euler's criterion and the supplementary law for two imply that \(2\) is a nonsquare and has the full two-part of \(p-1\), namely four, in its order. If \(p\equiv3,7\pmod8\), \(p-1\) has two-part two, so its order cannot have two-part four. The remaining primes in \(W\) are \(1\bmod8\). Hence
\[
                    A(N)\equiv \mathbf1_{\{W\equiv5\pmod8\}}\pmod2.
\tag{2}
\]
This costs polynomial bit work in \(\log N+\log(m+1)\). A proper value of a gcd in (1) already supplies a divisor. On distinct-prime semiprimes \(N\equiv5\pmod8\), one can equivalently test whether \(4\mid\operatorname{ord}_N(2)\). The pair \(1,5\bmod8\) has a prime of order two-part four, while the pair \(3,7\bmod8\) has no such order.

More generally the base in (1) can be a public unit \(a=2z^2\bmod N\) with \(z\) a unit and a checked \(a^m=1\bmod N\). The local quadratic signs used in the proof are the same. Thus a certified auxiliary field \(\mathbb F_{\ell^m}\) with \(N\mid\ell^m-1\) supplies this readout if its characteristic is two or if a square-coset identity \(\ell\equiv2z^2\pmod N\) is given. The field degree can be used just as a binary exponent for the readout. Possessing an arbitrary characteristic with \(N\mid\ell^m-1\) gives no such character correlation from this proof.

One paid source branch uses \(t=(\operatorname{oddpart}(B!))^{\lceil\log_2 N\rceil}\) and \(m=2^{\lceil\log_2 N\rceil}t\). This binary exponent has \(O(B\log(B+2)\log N)\) bits, can be constructed in polynomial work in \(B+\log N\), and passes the verification when the odd part of \(\operatorname{ord}_N(2)\) is \(B\)-smooth. If trying independent uniform units \(z\) via \(a=2z^2\), the probability of passing that same order-multiple verification is exactly
\[
 \prod_{p\mid N}\frac{\gcd(t,o_p)}{o_p},\qquad o_p=\operatorname{oddpart}(p-1).
\tag{3}
\]
Squaring is a permutation on the odd part of the cyclic unit group, multiplication by two permutes it again, and the local odd components are independent. A uniform unit draw uses gcd rejection in expected polynomial work since \(\varphi(N)/N\ge1/(1+\omega(N))\); any proper gcd can also be taken as a split. Formula (3) is the probability of the verification event, not an estimate including those earlier or other factor exits. It does not give a uniform quarter-cost success bound.

## Point counts with a power substitution

In a finite field of size \(q\), put \(d=\gcd(N,q-1)\), \(H_q=(\mathbb F_q^\times)^N\), and \(h_q=(q-1)/d\). The nonzero fibers of \(x\mapsto x^N\) have size \(d\), while the zero fiber has size one. The gcd is paid by computing \(q\bmod N\) with binary exponentiation from its characteristic and degree. Whenever \(d=1\), substituting \(x^N\) for \(x\) throughout any fixed affine system merely permutes the \(x\)-coordinate. Every point count equals the count of the unpulled system. The result holds for simultaneous substitution in any number of separate coordinates, and holds at each field where the gcd is one. A value \(1<d<N\) already gives a factor.

For example, in characteristic two the smooth curve defined by \(y^2+y=x^N\) has exact count
\[
\#C(\mathbb F_q)=q+2+d\sum_{u\in H_q}(-1)^{\operatorname{Tr}_{q/2}(u)}.
\tag{4}
\]
The map \(y\mapsto y^2+y\) has kernel of size two and image equal to the trace-zero space, so each affine fiber has size \(1+(-1)^{\operatorname{Tr}_{q/2}(x^N)}\). Here the absolute trace is onto because, as a polynomial, it is nonzero of degree \(q/2<q\). The term \(x=0\) contributes one to the character sum. There is one rational point at infinity, and genus \((N-1)/2\). Indeed, at infinity the odd pole order \(N\) forces ramification index two. With \(t=1/x\), the local element \(t^{(N+1)/2}y\) is a uniformizer and its difference from its conjugate under \(y\mapsto y+1\) has valuation \(N+1\). This is the different exponent of the totally ramified quadratic extension. There are no finite ramification points, by the derivative in \(y\), so Riemann–Hurwitz gives that genus. In particular, computing a full zeta numerator in an expanded representation takes \(N-1\) nonconstant coefficient positions. [Scholten and Zhu, genus and zeta degree](https://arxiv.org/pdf/math/0105005#page=1)

If \(q\) is odd and its characteristic does not divide \(N\), the analogous smooth curve \(y^2=x^N-1\) has one point at infinity and genus \((N-1)/2\). The latter follows from the separable degree-two cover with simple branches at the \(N\) roots and at infinity. Its count is
\[
 \#C'(\mathbb F_q)=q+1+\chi_q(-1)+d\sum_{u\in H_q}\chi_q(u-1),
\tag{5}
\]
with \(\chi_q(0)=0\). In (4) and (5), \(d=1\) gives \(q+1\), by summing a nontrivial additive or multiplicative character over the whole field after the permutation. The corresponding pullback with an arbitrary public function in place of the monomial can give a different baseline count; the substitution alone supplies no correction in that case.

Given the certified prime characteristic \(\ell\) and numerical extension degree \(b\) with \(q=\ell^b\), an explicit field can be constructed in expected bit work polynomial in \(b+\log\ell\). Sample a uniform monic degree-\(b\) polynomial, and test for factors by gcds with \(Z^{\ell^j}-Z\) for \(1\le j\le\lfloor b/2\rfloor\), computing successive Frobenius powers modulo the candidate. Irreducibility is equivalent to all these gcds being one. At least half the elements of \(\mathbb F_{\ell^b}\) have degree \(b\), by bounding the union of proper subfields by \(\sum_{j\le b/2}\ell^j\) for \(b\ge2\). Thus a uniform monic polynomial passes with probability at least \(1/(2b)\); for \(b=1\) all linear polynomials pass. This prices the field if its numerical degree is small. A literal field element costs \(b\) coefficient positions even if \(b\) is written in binary.

In that field, sample uniform nonzero \(x\), store \(x^N\), and stop after all \(h_q\) distinct images have appeared. This uses \(O(h_q\log(h_q+1))\) expected draws by uniform coupon collection with known population size, and needs no factorization of \(q-1\). Each power, trace or character evaluation and dictionary update costs polynomial work in \(\log q+\log N\). It gives an exact paid small-image evaluation of (4) or (5). When \(d=N\), the readout in (1) is already available in characteristic two or with the stated square-coset certificate. A different characteristic with a small image does not by itself connect either character sum to the desired parity.

There is also a dyadic low-precision simplification in (4). Write \(b=2^a b_o\) with \(b_o\) odd. The trace-one elements for \(x^N\) form a union of full \(2^a\)-element orbits under \(x\mapsto x^{2^{b_o}}\). For \(a\ge1\), an orbit of smaller size lies in \(\mathbb F_{2^{b/2}}\), whose elements have absolute trace zero from \(\mathbb F_{2^b}\); for \(a=0\) the orbit statement is automatic. Consequently the affine count differs from \(2q\) by a multiple of \(2^{a+1}\), and the projective count is one modulo \(2^{a+1}\). This conclusion concerns that particular field and output precision.

## What a predeclared field library sees

At scale \(X\), fix a field library independently of the unknown moduli with prime factors in \([X,2X]\). Write \(q_i\) for its field sizes, and suppose \(\sum_i\log q_i=X^{o(1)}\). In particular this includes a target-sized list of explicit fields with target-sized bit lengths. There are at most \((\log 2)^{-1}\sum_i\log q_i\) distinct prime divisors of \(\prod_i(q_i-1)\). Including the field characteristics in the exceptional set adds at most the library size. Thus outside \(X^{o(1)}\) primes, every field is in the permutation branch for a product of two such primes. By the fixed-modulus prime number theorem, each class \(1,3,5,7\bmod8\) still contains \(\gg X/\log X\) unexcluded primes in \([X,2X]\). [Prime number theorem in fixed arithmetic progressions, Theorem 6.1.1](https://alexkontorovich.github.io/PrimeNumberTheoremAnd/blueprint/corollaries-chapter.html)

In particular both residue-pair families \(\{1,5\}\) and \(\{3,7\}\) contain \(\gg X^2/(\log X)^2\) distinct balanced products with \(N\equiv5\pmod8\). For both families every pure monomial substitution in the library has the same baseline response. The two families have opposite target parity. This gives a test of these fixed-library count corrections, including when probed adaptively within the fixed library. It does not apply to an auxiliary characteristic constructed from the particular integer \(N\), to a separate \(N\)-dependent curve construction changing the baseline, or to algorithms using the full integer independently of these responses. Even the stronger order readout (1) still needs its exponent supplied at target cost on general inputs.
