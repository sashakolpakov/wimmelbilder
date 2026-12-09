# Hecke trace dimension and universal support

The full determinant-\(N\) Hecke correspondence already has a one-dimensional arithmetic trace equal to \(\sigma(N)\). This is an exact source specification. The standard modular-symbol algorithm does not evaluate that source in time polynomial in the bit length of \(N\), and a universal representative written as individual matrices necessarily has at least \(\sigma(N)\) nonzero terms. The support statement does not bound direct scalar aggregation or an implicit representation. No evaluator at the all-input classical expected \(L_N[1/4,O(1)]\) bound is supplied here.

## A one-dimensional exact trace

Let \(\Gamma=\operatorname{PSL}_2(\mathbb Z)\), and let \(\mathcal M_N\) be the integral matrices of positive determinant \(N\), modulo simultaneous sign. Right multiplication by \(\Gamma\) changes the oriented basis of the column lattice. Thus \(\mathcal M_N/\Gamma\) parametrizes the index-\(N\) sublattices of \(\mathbb Z^2\). A column Hermite normal form is
\[
 \begin{pmatrix}a&b\\0&d\end{pmatrix},
 \qquad a,d>0,\quad ad=N,\quad 0\le b<a.
\]
There are consequently
\[
             |\mathcal M_N/\Gamma|=\sum_{a\mid N}a=\sigma(N)       \tag{1}
\]
cosets. Transposition gives the same count for left cosets.

On \(H^0(\Gamma,\mathbb Q)=\mathbb Q\), use the usual unnormalized Hecke correspondence: restrict a constant, transport it, and sum over the finite fibers. Each coset contributes the identity on this line, so its trace is \(\sigma(N)\). This calculation agrees with the trivial-coefficient case of the cohomological formula in Popa--Zagier, equation (3). A one-dimensional target therefore exists uniformly for every \(N\); acquiring its scalar is the requested divisor-sum problem itself. The [existing exact-divisor-sum receiver](weighted-divisor-coefficients-and-singleton-primes.md) applies once that scalar is actually obtained.

## The explicit universal representative has large support

Put \(\mathcal R_N=\mathbb Q[\mathcal M_N]\), and use
\[
 S=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
 U=\begin{pmatrix}1&-1\\1&0\end{pmatrix},\qquad T=US
\]
in \(\Gamma\). Let \(T_N^\infty\) sum representatives of the left cosets that fix infinity. Suppose a finite rational sum \(\widetilde T_N=\sum_M c_M M\) satisfies
\[
\begin{split}
 &(1-S)\widetilde T_N-T_N^\infty(1-S)\in(1-T)\mathcal R_N,\\
 &\widetilde T_N(1+S)\in(1+U+U^2)\mathcal R_N,\qquad
 \widetilde T_N(1+U+U^2)\in(1+S)\mathcal R_N .
\end{split}                                                     \tag{2}
\]
Popa--Zagier's Theorem 1(i) gives \(\sum_{M\in K}c_M=-1\) for every right coset \(K\subset\mathcal M_N\). Each coset must contain a nonzero coefficient. The cosets are disjoint, and (1) proves
\[
             |\operatorname{supp}\widetilde T_N|\ge\sigma(N).
                                                                    \tag{3}
\]
For \(N>1\), this is at least \(N+1\). Listing all nonzero individual matrices therefore cannot meet the quarter-exponential bound, regardless of cancellations among their later actions. This concerns exactly the universal representatives satisfying (2). A representative specialized to one module, a compact circuit, or an algorithm that computes only the trace need not have this support. The theorem is over \(\mathbb Q\); no unproved small-characteristic transfer is used. [Popa--Zagier, Theorem 1 and equation (3)](https://arxiv.org/pdf/1711.00327#page=2)

## The primitive correspondence is different

The single double coset of \(\operatorname{diag}(1,N)\) contains the primitive determinant-\(N\) matrices. It parametrizes lattices with cyclic quotient. Such lattices are kernels of surjections \(\mathbb Z^2\to\mathbb Z/N\mathbb Z\), with two surjections having the same kernel precisely when they differ by an automorphism of the target. Counting primitive pairs modulo \(N\) gives its degree
\[
 \psi(N)=
 \frac{N^2\prod_{p\mid N}(1-p^{-2})}
      {N\prod_{p\mid N}(1-p^{-1})}
 =N\prod_{p\mid N}(1+p^{-1}).
\]
This is not \(\sigma(N)\) on general inputs: at \(N=p^2\), the two degrees are \(p^2+p\) and \(p^2+p+1\). Decomposing a determinant-\(N\) matrix by the gcd \(g\) of its entries yields the identity
\[
                  \sigma(N)=\sum_{g^2\mid N}\psi(N/g^2).
\]
The factorizations in these counting proofs are identities, not supplied computational data. Replacing the full correspondence by one primitive double coset must retain this distinction.

## What the examined algorithms pay

Best et al., section 5.1, price the standard modular-symbol action of \(T_N\) on a dimension-\(d\) space at \(\widetilde O(Nd)\) field operations: it sums \(\sigma(N)\) cosets and uses continued fractions for reduction. Their section 5.2 trace-formula estimate with \(O(\sqrt N)\) summands assumes precomputed class numbers and factorizations of the index and level. These are algorithm descriptions with their hypotheses, not lower bounds for other evaluators. [Computing Classical Modular Forms, sections 5.1--5.2](https://research-information.bris.ac.uk/ws/portalfiles/portal/253332734/cmfs_mf_101120_scrubbed.pdf#page=15)

Basmaji's small generating set of test symbols reduces the number of vectors to which \(T_N\) is applied, but those images must still be acquired. Stein explicitly records that this trick leaves the fixed-space asymptotic order unchanged. [Basmaji's trick](https://www.wstein.org/books/modform/modform/modular_symbols.html#basmaji-s-trick)

There is a distinct compression possibility: in weight two and fixed level \(m\), matrices may be grouped by their reductions modulo \(m\). Weber's FastHeckeOperator, presented by Wiese, uses this for prime indices. Its four-page description supplies the representation and performance examples, but no uniform unfactored-composite quarter-cost theorem. Such grouping can merge many cosets, so (3) does not obstruct it. The missing operation is a sufficiently fast computation of the grouped multiplicities, or of their required scalar combination. No numerical fixture was run for this source review. [FastHeckeOperator](https://math.uni.lu/wiese/CMF/resources/FastHeckeOperator.pdf)
