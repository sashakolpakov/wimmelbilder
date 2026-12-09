# A real cyclotomic sign and the cost of sampling its observation patterns

Take a Blum semiprime \(N=pq\) with distinct \(p,q\equiv3\bmod4\), put \(\chi=(\cdot/N)\), \(H=\ker\chi\) on units, and let \(\zeta=\exp(2\pi i/N)\). For a unit \(t\), define
\[
 \eta_t=\prod_{a\in H/\{\pm1\}}
 \frac{\zeta^{ta}-\zeta^{-ta}}{\zeta^a-\zeta^{-a}}.
\]
One may take either representative in each pair. Each quotient is a real cyclotomic unit since both differences are roots of unity times units of the form \(1-\zeta^j\) with \((j,N)=1\). The product is fixed by \(H\), so belongs to \(K=\mathbb Q(\sqrt N)\). This construction uses the classical Gauss-lemma product, whereas an [earlier alternating sine product](bounded-degree-cyclotomic-trace-targets.md) uses a different conductor and pairing.

**The measured bit.** At the ramified primes the exact reductions are
\[
                     \eta_t\bmod\mathfrak p=(t/q),\qquad
                     \eta_t\bmod\mathfrak q=(t/p).
\]
Indeed, the image of \(H/\{\pm1\}\) on the nonzero residue pairs modulo \(q\) has constant multiplicity \((p-1)/2\). In characteristic \(p\), the image of \(\zeta\) is a primitive \(q\)-th root. In the resulting product one may choose the lower-half representatives modulo \(q\). Multiplication by \(t\) permutes their pairs; each time the upper-half representative is used it contributes minus one. Gauss's lemma gives \((t/q)\), and the odd multiplicity preserves it. Interchange the primes for the second formula. [Gauss's lemma](https://crypto.stanford.edu/pbc/notes/numbertheory/gausslemma.html)

For \(U=\prod_{a\in H}(1-\zeta^a)\), the [canonical mixed unit](cyclotomic-products-and-mixed-unit-residues.md), one has
\[
                  \eta_t^2=U^{\,\chi(2)(\chi(t)-1)}.
\]
Squaring restores all \(a\in H\). Express each difference using \(1-\zeta^{2a}\). The monomial factor is one by pairing \(a,-a\); the complementary-index product of \(1-\zeta^a\) equals \(1/U\) since \(\Phi_N(1)=1\). Thus when \(\chi(t)=+1\), the number \(\eta_t\) is literally \(+1\) if \(t\) is a square modulo \(N\) and \(-1\) otherwise. For \(\chi(t)=-1\), its ramified reductions are opposite. The rational trace then has residues \(+2,-2\) in some order, since ramified conjugation fixes the residue field. Evaluating this trace modulo \(N\) suffices for a proper gcd on every such input. The one-bit decision on the positive-Jacobi coset and modular trace evaluation on the negative-Jacobi coset are different computational tasks.

**A paid source with prescribed observations.** Let \(k\ge1\) and choose public offsets \(a_i\bmod N\) for which each offset and pairwise difference is a unit. These requirements have direct gcd checks. Zero shifts or exact duplicates would encode prescribed constraints and can be removed first. We observe the \(k\) Jacobi symbols \(\chi(t+a_i)\). Fix a public base unit \(t_0\), for example \(1\) or a negative-Jacobi unit obtained by uniform sampling and gcd tests. With a chosen label bit \(e\), draw
\[
                          t=t_0(-1)^e z^2\bmod N
\]
for uniform unit \(z\). Given \(e\), the two local components are independent and uniform on their designated Legendre classes. For \(t_0=1\) this supplies an exactly known \(\eta_t=(-1)^e\). For a negative-Jacobi base it gives \(\eta_t=(-1)^e\eta_{t_0}\). Indeed multiplication by \(h=(-1)^ez^2\in H\) gives \(\eta_{t_0h}=\eta_h\eta_{t_0}\) by reindexing, and \(\eta_h=(-1)^e\). The sampler supplies this multiplier. Computing the base trace modulo \(N\) remains a separate operation. [Previous negative-Jacobi coset sampler](../round103_character_sampler.md)

For any prescribed sign vector \(y\), conditional on a fixed label, the probability of receiving exactly \(y\) with all shifts units differs from \(2^{-k}\) by at most
\[
    \Delta=\frac{(4k+4)^2}{\sqrt N}
               +\frac{2k}{p-1}+\frac{2k}{q-1}.
\]
To prove this, temporarily replace any zero observation by an independent fair sign. The nonempty Walsh moment on a subset \(S\) then agrees with the product moment using the Jacobi symbol extended by zero. At an input prime \(\ell\), write \(f(X)=\prod_{i\in S}(X+a_i)\). Conditional on local sign \(\gamma\) of \(t\), its moment is
\[
 \frac{\sum_{u\ne0}(f(u)/\ell)+\gamma\sum_{u}(uf(u)/\ell)}{\ell-1}.
\]
Both \(f,Xf\) are squarefree with distinct linear factors. The complete quadratic character-sum bound gives absolute value at most \((4k+4)/\sqrt\ell\), including the omitted \(u=0\) term. Independence multiplies the two bounds. Fourier inversion on the sign cube now bounds the error of a single cell by \((4k+4)^2/\sqrt N\). Restoring the actual zero flags costs at most the other two terms in \(\Delta\), by a union bound within the local sign classes. [Quadratic residue patterns and the Weil bound, Theorem 2.1](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/QuadraticResiduePatterns.pdf#page=2)

Trial division through \(\lceil128\,2^k(k+1)^2\rceil\) either finds a factor or makes \(\Delta<2^{-k-1}\). Repeating the original sampler with the specified label therefore returns a factor or a legal sample in the requested cell in expected \(O(2^k)\) unit draws, plus the stated trial division. Each draw costs polynomial work in \(k,\log N\); proper gcds encountered in obtaining units or testing observations are retained. For \(k=O(Q_N)\), all these costs fit \(L_N[1/4,O(1)]\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). This pays for a known labeled example or a known relative sign, according to the choice of base.

On balanced inputs, if the label is selected fairly and withheld, its conditional probability after seeing a particular legal pattern lies within \(O(2^k\Delta)\) of \(1/2\). For \(k=O(Q_N)\) this is \(N^{-1/2+o(1)}\). This statement conditions only on those symbol readings. Supplying the sampler's \(z\), or using additional arithmetic information about \(t\), changes the prediction problem. Short shifted-symbol patterns alone therefore preserve the missing bit on fresh draws, even though the cost of prescribing such patterns is within budget. No comparable modular evaluator for \(\operatorname{Tr}\eta_{t_0}\) on negative-Jacobi bases has been derived.

**Parity masks on a larger set of shifts.** Choose \(r\) offsets with the same unit and distinctness checks. For a binary \(k\)-by-\(r\) matrix of row rank \(k\), read the product of the shifted signs indicated by each row. A nonempty Walsh character of the \(k\) output readings is the product over the symmetric difference of its rows' supports. Full row rank makes that set nonempty. With one independent fair replacement for each zero *input shift* in the proof, repeated occurrences cancel as signs. The same character-sum bound applies to at most \(r\) factors. Consequently every requested vector of row readings, with every underlying shift a unit, has probability within
\[
     \Delta_r=(4r+4)^2/\sqrt N+2r/(p-1)+2r/(q-1)
\]
of \(2^{-k}\), conditional on either label. A dependent list is handled by checking the target's binary consistency and keeping a row basis. All masks and offsets here are fixed before drawing the new \(t\).

Choosing \(r\le\exp(O(Q_N))\), \(k=O(Q_N)\) and applying the cutoff \(\lceil128\,2^k(r+1)^2\rceil\) gives a factor or the prescribed legal row readings in expected quarter-exponent bit work on every Blum input. This includes specifying the matrix, checking the offsets, calculating the row products, and repeating rejected draws. On balanced inputs the posterior deviation using only these row readings remains bounded by \(O(2^k\Delta_r)=N^{-1/2+o(1)}\). In particular a row can combine exponentially many shifts on this scale and still have negligible correlation with the withheld bit. This is an arithmetic guarantee for actual public parity masks, with the acquisition and prediction costs distinguished.
