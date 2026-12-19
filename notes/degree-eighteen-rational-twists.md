# Two rational twist classes for four simultaneous anchors

Can the degree-\(18\) construction restrict the global admission equation to two square tests? Let \(N=pq\) with \(p,q>3\) distinct primes, and use four nodes and the monic polynomial \(f_0=N^2+LH\) from the simultaneous-anchor construction, with \(L=\prod_{i=1}^4(T-a_i)\). In particular \(f_0(a_i)=N^2\), \(f_0'(a_i)\) is a unit modulo \(N\), \(f_0(T+1)\) is Eisenstein at \(3\), and \(a_i\equiv0\bmod96\). Write \(K=\mathbb Q(\alpha)\) with
\[
 f(\alpha)=0,\qquad f=f_0+288NC L^2 .
\]
There is a public choice of the positive integer \(C\), of polynomial bit length, for which the product \(A=\prod_{i=1}^4(a_i-\alpha)\) satisfies
\[
 A\in\mathbb Q^\times K^{\times2}
 \quad\Longleftrightarrow\quad
 A\in K^{\times2}\ \text{or}\ -3A\in K^{\times2}.
\]
The construction also applies to a subproduct. It uses the source's even valuations and squarehood at the dyadic places. [Simultaneous original anchors](simultaneous-original-anchors.md)

**Which odd primes can occur in a rational twist?** Suppose \(A=c y^2\) with \(y\in K^\times\), taking \(c\) to be a signed squarefree integer. For \(\ell\mid c\) and every prime \(\mathfrak p\mid\ell\) of \(K\),
\[
 0\equiv v_{\mathfrak p}(A)\equiv e(\mathfrak p/\ell)\pmod2 .
\]
If all these indices are even, the characteristic polynomial \(f\) of multiplication by \(\alpha\) is a square modulo \(\ell\). Indeed, use the lattice of the full ring of integers to compute that characteristic polynomial. At \(\mathfrak p\), the filtration by powers of \(\mathfrak p\) modulo \(\ell\) has \(e(\mathfrak p/\ell)\) successive quotients isomorphic to its residue field. On every quotient the action is multiplication by the residue of \(\alpha\). The local characteristic polynomial is therefore an even power, and their product is a square. The implication also holds when \(\ell\) divides the index of \(\mathbb Z[\alpha]\).

**How can one exclude all odd primes other than \(3\) at once?** There is a unique monic degree-\(9\) polynomial \(B\in\mathbb Z[1/2][T]\) such that \(\deg(f_0-B^2)<9\). Starting with \(T^9\), match the coefficients in degrees \(17,\ldots,9\) in decreasing order. Each new coefficient is determined by multiplication by \(2\). Since \(\deg L^2=8\), the same \(B\) works for every \(C\). Reducing the recursion modulo any odd \(\ell\) shows that \(f\bmod\ell\) is a square exactly when \(f-B^2\equiv0\bmod\ell\).

Divide by the monic \(L^2\) to write
\[
 f_0-B^2=bL^2+J,\qquad b\in\mathbb Z[1/2],\qquad \deg J<8.
\]
Here \(J\ne0\). Otherwise \(B(a_i)^2=N^2\) gives \(B(a_i)=\pm N\) in \(\mathbb Q\). Differentiating at \(a_i\) gives \(f_0'(a_i)=2B(a_i)B'(a_i)\equiv0\bmod N\), contradicting the prescribed derivative.

Clear powers of two from the denominators of \(J\) and take the positive gcd \(D\) of its resulting integer coefficients. Starting with \(D\), repeatedly divide by its gcd with \(288N\) until the remaining integer \(M\) is coprime to \(288N\). Choose
\[
 288NC+b\equiv1\pmod M .
\]
This uses one modular inverse; the condition for \(M=1\) is empty. Any odd prime \(\ell\nmid288N\) for which \(f-B^2\) vanishes coefficientwise must divide every coefficient of \(J\), by uniqueness of the remainder modulo the monic \(L^2\). It must then divide \(M\). But the quotient \(288NC+b\) is \(1\bmod\ell\), a contradiction. At each \(\ell\mid N\), \(a_i\) is a simple root of \(f\bmod\ell\); this also excludes a polynomial square. Hence the only possible odd prime in the squarefree \(c\) is \(3\).

To retain positivity, put \(U=2+\lVert f_0\rVert_1\) and take the least integer \(C\) in the prescribed progression at least \(1+(\lVert H\rVert_1U^{14})^2\). This gives the original positive bound with an increment smaller than \(M\). The recursion for \(B\), the polynomial remainder and the gcd use fixed degrees and numbers of polynomial bit length in the written coefficients and nodes. Thus \(\log(1+C)\) remains polynomial in the input lengths. Monicity, the node values and derivatives, and the congruences modulo \(32\) and \(9\) survive. The choice uses only public data, so conditioning on it preserves the private root fibers. No discriminant factorization or squarefreeness hypothesis enters.

**What remains at \(2\) and \(3\)?** Modulo \(2\), the prescribed polynomial is \(T^{18}+T^9+1=\Phi_{27}(T)\), irreducible since \(2\) has order \(18\bmod27\) (\(2^9\equiv-1\), \(2^6\not\equiv1\)). Thus \(2\) is unramified and inert. Even valuations exclude \(2\mid c\). Moreover \(A\) is a dyadic square, so \(c\) must be square in this unramified local field. If an odd rational integer \(c\) is such a square, its unit root reduces to \(1\) modulo \(2\), since \(Y^2=1\) in the residue field has a unique root. Its square is therefore \(1\bmod4\). Among \(1,-1,3,-3\), only \(1,-3\) survive. In fact \(-3\) is square there: the residue field contains \(\mathbb F_4\), and a root of \(Y^2+Y+1\) lifts by Hensel's lemma.

At \(3\), the uniformizer \(\pi=\alpha-1\) satisfies \(\pi^{18}/3\equiv-f(1)/3\equiv-1\bmod\pi\) by Eisenstein and \(f(1)\equiv3\bmod9\). Hence \(-3/\pi^{18}\) has residue \(1\) and is a square by Hensel's lemma. The field has no real places. These local calculations restrict the possible rational twist. Its existence requires one of the two displayed square equations in \(K\); the probability of that event on the modified source remains undetermined. [Global rational-twist admission](rational-twist-admission.md)
