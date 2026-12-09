# Repeated specialization preserves the square relations of large polynomial lists

Use the [wide-window monic family](wide-window-norm-family-formal-square-kernel-2026-12-05.md). Put \(n=\log N\) and \(Q_N=n^{1/4}(\log n)^{3/4}\). On its initial unit branch, the family has \(J=\Theta(N)\) distinct irreducible integer polynomials \(f_t\) of degree \(d=O(n^{1/4})\), indexed by \(0\le t<J\). Let \(K_t=\mathbb Q[X]/(f_t)\) and let \(\theta_t\) be the class of \(X\). This note concerns exact relations in these characteristic-zero fields.

Let \(P_1,\ldots,P_m\) be nonzero integer polynomials. For some fixed constant, the list size, degrees and coefficient bit lengths are all bounded by \(\exp(O(Q_N))\). The list may depend on a prefix of at most \(\exp(O(Q_N))\) earlier field draws. Fix the list before drawing any of the new fields. Put \(b=\lfloor\log_2 N\rfloor\). Sampling
\[
                  \ell=1+\lceil 3m/b\rceil                            \tag{1}
\]
distinct new indices uniformly without replacement has the following property with failure probability at most \(N^{-1/3}+N^{-1+o(1)}\). Every list entry has nonzero value at every sampled field. The intersection of the square-relation kernels in the sampled fields is exactly the square-relation kernel of the list over \(\mathbb Q(X)\). The number \(m\) in (1) can be replaced by the square-class rank \(\rho\) of the list if it is known. All probability bounds are uniform over the prefixes and lists within the stated size bounds.

There is also a simultaneous statement for the full set of integer polynomials in a fixed degree and coefficient box. For that statement the polynomials to be checked may be chosen after seeing all the sampled indices.

## An exceptional-set bound for one polynomial

Fix a nonzero \(A\in\mathbb Z[X]\) of degree and coefficient bit length \(\exp(O(Q_N))\) that is nonsquare in \(\mathbb Q(X)\). In the generic field of
\[
        f_T(X)=2+V(X)(X^2+2(w+NT))
\]
the class \(\theta\) is transcendental over \(\mathbb Q\), and \(\mathbb Q(T,\theta)=\mathbb Q(\theta)\) by solving for \(T\). The defining polynomial is irreducible over \(\mathbb Q(T)\) as proved in the original wide-window argument. Thus adjoining \(\sqrt{A(\theta)}\) gives an extension of degree \(2d\) over \(\mathbb Q(T)\).

Choose \(1\le c\le 1+\binom{2d}{2}\) so that \(\theta+c\sqrt{A(\theta)}\) separates the \(2d\) embeddings. Two distinct embeddings cannot agree on both generators, and equality at a given pair rules out at most one value of \(c\). As in the original argument the monic resultant
\[
 R_A(T,Z)=\operatorname{Res}_X(f_T(X),(Z-X)^2-c^2A(X))
\]
is irreducible in \(\mathbb Q[T,Z]\), and its degree in \(Z\) is \(2d\). Its degree in \(T\) is at most \(D' = \max(2,\deg A)\). The logarithm of its coefficient \(\ell^1\)-norm is bounded by
\[
 \log((d+D')!)+D'\log\|f_T\|_1
       +d\log\|(Z-X)^2-c^2 A(X)\|_1 .
\]
This follows by expanding the Sylvester determinant in its actual dimension, which is at most \(d+D'\), with at most \(D'\) rows from \(f_T\) and \(d\) from the other input. The bound is \(\exp(O(Q_N))\) uniformly under the stated size constraints. The same bound applies to the logarithm of the rational projective height.

If \(A(\theta_t)\) is an ordinary square in \(K_t\), including zero, then \(R_A(t,Z)\) has a root of degree at most \(d\). It retains degree \(2d\) by monicity, so it is reducible. Over \(\mathbb Q\), Theorem 1.1 of Paredes–Sasyk bounds the number of reducible specializations by a constant times
\[
        2^{25D_Z}D_Z^{26}D_T^{21}(1+\log H)^6\sqrt J,
\]
where \(D_Z,D_T,H\) are the resultant's degrees and height. The constant-in-\(T\) case has no reducible specializations. Here \(D_Z=O(n^{1/4})\), and \(D_T,1+\log H\le\exp(O(Q_N))\). The number of exceptional indices is at most \(N^{1/2+o(1)}\), uniformly in \(A\). This is a counting argument and does not construct the resultant. [Paredes–Sasyk, Theorem 1.1](https://arxiv.org/pdf/2202.10420v2)

## From one word to a large list

For the binary vector \(e\in\mathbb F_2^m\), take \(A_e=\prod_i P_i^{e_i}\). The degree and log coefficient \(\ell^1\)-norm of every such product are bounded by \(\exp(O(Q_N))\), by addition of degrees and submultiplicativity of the norm. The image of the binary product map in \(\mathbb Q(X)^\times/\mathbb Q(X)^{\times2}\) has dimension \(\rho\le m\). For each nonzero class in that image fix one product representative for the proof. Every polynomial that is a square in \(\mathbb Q(X)\) is a square in \(\mathbb Q[X]\), by unique factorization. In particular, if two product representatives have the same rational square class, their product is a polynomial square. On fields where all list entries are nonzero this implies that they have the same field square class.

Condition on the entire prefix and the fixed list. There are \(M=J-h=\Theta(N)\) unused indices, where \(h\) is the length of the prefix. A fixed nonsquare representative has at most \(B_A=N^{1/2+o(1)}\) exceptional unused indices. The probability that all \(\ell\) new draws are among them is
\[
    \frac{\binom{B_A}{\ell}}{\binom{M}{\ell}}\le (B_A/M)^\ell\le N^{-\ell/3}
\]
for large \(N\), with probability zero if fewer than \(\ell\) can pass. Here one may take \(B_A\) to be the actual exceptional count. The constant \(1/3\) absorbs the uniform \(o(1)\) before taking the power \(\ell\). Union over at most \(2^\rho-1\) classes gives failure at most \(N^{-1/3}\) under (1), since \(2^\rho\le N^{\rho/b}\) and \(\ell\ge1+3\rho/b\). The union bound does not enumerate products or require that the bad sets be independent.

An index has \(P_i(\theta_t)=0\) exactly when \(f_t\) divides \(P_i\) in \(\mathbb Q[X]\). The number of indices with any such zero is at most \(\sum_i \lfloor\deg P_i/d\rfloor=\exp(O(Q_N))\), since the \(f_t\) are distinct monic irreducibles of equal degree. The probability that the new sample contains any such index is \(N^{-1+o(1)}\). When neither failure occurs, rational square relations remain valid in every field, and a representative of every nonzero class survives as a nonsquare in at least one sampled field. The same is true of every product in that class by the polynomial-square observation. This proves the asserted kernel equality.

The new sample can be drawn and its defining polynomials written in expected \(\exp(O(Q_N))\) bit work, using the rank sampler of the wide-window note. The number of stored indices and the written size of each polynomial satisfy this bound. The theorem identifies the common field kernel with the symbolic kernel. It does not assume an efficient procedure to learn arbitrary field kernels from individual square tests.

## One sample for a whole coefficient box

Fix degree cap \(D\) and nonnegative coefficient bit cap \(H\) with \(D+1,H+1\le\exp(O(Q_N))\). Consider all nonzero \(A\in\mathbb Z[X]\) of degree at most \(D\) and coefficients of absolute value at most \(2^H\). This set has at most \(2^S\) members, where \(S=(D+1)(H+2)\), since every coefficient has at most \(2^{H+1}+1\) choices. With
\[
                    \ell=1+\lceil3S/b\rceil
\]
new uniform distinct indices, the same per-polynomial probability and union bound show the following, with probability at least \(1-N^{-1/3}\). For every polynomial in the box, being a square at all sampled fields is equivalent to being a square in \(\mathbb Q[X]\). In this statement zero evaluations are counted as ordinary field squares. They are already included in the bad-specialization bound for each nonsquare, so there is no separate need to exclude all zeros across the box. Rational squares always pass. Since the event is simultaneous for the entire box, the polynomial to be checked can be selected after the sample. The sample still has written cost \(\exp(O(Q_N))\).

This classifies square relations in the named family with the stated list and sampling hypotheses. The original factoring-source probability, which must count matching and usable saved-root conditions on the same record, is outside this theorem. The all-input quarter-exponent bound remains open.
