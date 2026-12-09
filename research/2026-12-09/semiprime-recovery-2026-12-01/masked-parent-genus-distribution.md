# The genus distribution of the masked binary parent

Let \(N=pq\) for distinct primes \(p,q\ge5\), \(n=\lceil\log_2(24N)\rceil\) and \(X=2^{n^3}\). Fix a helper \(s\in\{2N,6N\}\). Put \(M=4s\), \(a=2s-1\), \(K=\mathbb Q(\sqrt{-s})\), \(H=\operatorname{Pic}(\mathcal O_K)\), and \(U=(\mathbb Z/M)^\times\). The field has fundamental discriminant \(-M\) and \(\mathcal O_K=\mathbb Z[\sqrt{-s}]\).

Use the [masked-parent sampler](unconditional-half-height-three-square-root-source.md) with an independent fair choice between the two local square roots at each accepted prime. Write \(\mathcal G_a\) for the genus whose signs at the odd primes \(r\mid s\) are \((a/r)=(-1/r)\). For every class \(c\in\mathcal G_a\), the probability of \(c\), conditional on this helper and acquisition of its prime parent, is
\[
  \frac{1+O(\exp(-c_0 n^{3/2}))}{|H^2|}
\]
for an absolute \(c_0>0\) and sufficiently large \(N\). All parents belong to \(\mathcal G_a\). This law averages over the mask, before testing the reduced coefficient for a gcd or running the independent ternary witness trial.

## From the prime draws to ideals

The sampler draws a uniform \(h\in U\) and sets \(b=ah^2\bmod M\). Its first factor is either \(\ell=1\) or a split prime \(\ell\le X\) coprime to \(M\), drawn independently of \(h\). In the latter case choose one ideal above \(\ell\) uniformly, independently of the second prime \(P\), and denote it by \(\mathfrak l\). For \(\ell=1\) use the unit ideal. The sampler draws \(P\) uniformly from the positive integers up to \(X\) congruent to \(b/\ell\bmod M\), requiring a split prime distinct from \(\ell\). Since \(h^2\) is uniform on \(U^2\), for fixed \(\ell\) every integer in the residue coset \(a\ell^{-1}U^2\) has proposal weight
\[
 \frac{M}{X|U^2|}\bigl(1+O(M/X)\bigr).
\]
Indeed each occupied residue has either \(\lfloor X/M\rfloor\) or \(\lceil X/M\rceil\) representatives. The splitting character of \(K\) is \(+1\) on this coset by quadratic reciprocity at \(a\) and the split-prime test at \(\ell\).

Choose the ideal \(\mathfrak P\) above \(P\) by its independent fair local sign. With \(L=\ell P\), combine the chosen roots into \(T^2\equiv-s\bmod L\), using the convention \(\sqrt{-s}\equiv T\) at the chosen ideals. Then
\[
 J=(L,-T+\sqrt{-s})=\mathfrak l\mathfrak P.
\]
The positive form \([L,2T,(T^2+s)/L]\) corresponds to \([J]\) under the proper form–ideal correspondence. For an ideal prime to \(M\), its genus signs are the quadratic characters \((\operatorname{Nm}J/r)\) at the odd ramified primes \(r\). These signs determine its coset modulo \(H^2\) because the genus field is generated over \(K\) by the square roots of the odd prime discriminants. Thus the norm condition \(\ell P\in aU^2\bmod M\) fixes precisely the stated genus of the parent. [Cox, Theorems 5.30 and 6.1](https://www.math.utoronto.ca/~ila/Cox-Primes_of_the_form_x2%2Bny2.pdf#page=133)

## Comparing two classes in the genus

Let \(G\) be the ray class group of \(M\mathcal O_K\), with surjection \(\pi:G\to H\) and ideal norm map \(\nu:G\to U\). The latter is well defined since a principal generator congruent to one modulo \(M\mathcal O_K\) has norm one modulo \(M\). For fixed \(\mathfrak l\), the possible ray classes of \(\mathfrak P\) for a desired parent class \(c\) are
\[
 S_c=\{g\in G:\ \nu(g)\in a\ell^{-1}U^2,\ \pi(g)=c[\mathfrak l]^{-1}\}.
\]
If \(c,c'\) lie in the same genus, lift a square root of \(c'/c\) from \(H\) to \(v\in G\). The translation \(g\mapsto gv^2\) bijects \(S_c\) with \(S_{c'}\). At least one such set in \(\mathcal G_a\) is nonempty by Dirichlet's theorem applied to a split residue in the coset. The bijections make all of them nonempty.

Apply Thorner–Zaman's Theorem 1.4 to the ray class field over \(K\), using its entire abelian Galois group \(G\). Here the base degree is two, every Hecke conductor divides \(M\mathcal O_K\), and the theorem's size parameter \(D_K \max_{\chi}\operatorname{Nm}(\mathfrak f_\chi)\,2^2\) is at most \(4M^3\), with \(D_K\) the absolute discriminant. Its polynomial threshold is therefore satisfied by \(X\) for all sufficiently large \(N\). The count of unramified prime ideals of norm at most \(X\) in ray class \(g\) is
\[
 \frac{\operatorname{Li}(X)-\chi_*(g)\operatorname{Li}(X^\beta)}{|G|}
 \left(1+O(e^{-c_1 n^{3/2}})\right).
\]
The secondary term is omitted if absent. The possible exceptional character is real, including the possibility that it is trivial. Thus each pair \(g,gv^2\) has exactly the same main term. The displayed relative error follows from the two savings in Theorem 1.4, with \(\log X\asymp n^3\) and log size parameter \(O(n)\). [Thorner–Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=4)

It remains to pass to the degree-one prime ideals actually sampled. Theorem 3.3 gives \(1-\beta\ge e^{-O(n)}\) here. Even for exceptional sign \(+1\), integrating from \(X^\beta\) to \(X\) bounds the numerator below by \((X-X^\beta)/\log X\ge X e^{-O(n)}/\log X\). The ray class sequence gives \(|G|\le |H|M^2=e^{O(n)}\), for instance by counting reduced forms of discriminant \(-M\) to bound \(|H|=O(M)\). Every single main term is consequently at least \(X e^{-O(n)}/\log X\). Discarding degree-two primes, primes over \(M\), and primes over the forbidden \(P=\ell\) removes \(O(\sqrt X+\log M+1)\) prime ideals, even before restricting to \(g\). Their relative contribution is absorbed in the displayed error. [Thorner–Zaman, Theorem 3.3](https://arxiv.org/pdf/1803.02823#page=12)

Summing over the bijections proves equal relative counts in every compatible ordinary class to the same accuracy. Each oriented prime ideal has half its rational prime's proposal weight, and the rounding error \(O(M/X)\) is smaller still. Normalizing the counts gives the claimed distribution given \(\ell,\mathfrak l\) and acceptance, and hence also after mixing over both first-factor branches. The computation uses only the sampler's integer operations. The ray class field and its groups enter the count.

## The first minimum

Let \(\rho_s(d)=\#\{u\bmod d:u^2\equiv-s\bmod d\}\), with \(\rho_s(1)=1\). For \(1\le d<\sqrt{s}\) coprime to \(M\), there are exactly \(\rho_s(d)\) classes in \(\mathcal G_a\) with first minimum \(d\) if \((d/r)=(-1/r)\) at every odd \(r\mid s\), and zero otherwise. Indeed every class has one properly reduced form with the usual boundary convention. For leading coefficient \(d\), its possibilities are
\[
 [d,2u,(u^2+s)/d],\qquad -d<2u\le d.
\]
For \(d<\sqrt{s}\), the last coefficient exceeds \(d\) automatically. All these forms are primitive since \(-4s\) is fundamental. The represented integer \(d\) is coprime to the discriminant, so it gives exactly the genus signs above. Dividing the count by \(|H^2|\) gives the reference probability, with the proved relative error wherever positive.

Over the full range \(d\le 2\sqrt{s/3}\) the number in any genus is at most \(\rho_s(d)\): the last coefficient and the boundary convention only discard candidates. Since \(s\) is squarefree and \(v_2(s)=1\), each prime dividing \(2s\) contributes at most one root at exponent one and none at higher exponents. Every other prime power contributes at most two. In particular \(\rho_s(d)\le 2^{\omega(d)}\), including nonunit leading coefficients.

A deterministic CRT orientation can select among at most four local sign tuples for fixed primes and mask. Its probability for any event in the parent class or first minimum is at most four times the corresponding fair-orientation probability. In the single-prime branch conjugate ideals give inverse classes with the same first minimum. Additional gcd, representation and retry tests in the full worker have their own conditional probabilities.
