# What passive cosine observations determine at the quarter scale

An abstract passive cosine source needs only logarithmically many signs to distinguish a hidden tone, given a search over every candidate. The quarter-scale bounds below apply to statistical queries on short tuples, output rules of low degree in the signs, and protocols that compress each incoming record to a small alphabet. The proofs concern an unknown tone at a common public width. They give neither a lower bound for unrestricted algorithms on the raw transcript nor a target-cost acquisition from an unfactored integer. [Balanced Fourier experiment](balanced-period-fourier-reduction.md)

## Observation model and number of signs

For a public integer \(U\ge5\), let \(\mathcal C\) be a candidate set of odd integers \(p\) in \((U,2U)\), and put \(J=|\mathcal C|\). One passive record consists of a uniform label \(H\) from \(\{1,\ldots,U-1\}\) and a sign \(B\in\{-1,1\}\) with conditional mean
\[
 \mathbb E_p[B\mid H=h]=A_p c_p(h),\qquad c_p(h)=\cos(\pi ph/U).
\]
Records are independent at a fixed \(p\). The Fourier experiment has \(A_p=2-p/U\), with \(A_p\ge 1/3\) on the useful widths. In the restriction proofs one may use any candidate-dependent amplitudes \(0\le A_p\le1\). The null law is the same label law with independent fair signs. A recovery claim below chooses \(p\) uniformly from \(\mathcal C\). All public side data are common to that population. In particular the model does not give a different complete semiprime \(N\) as extra information for each candidate. [Exact terminal-sign law](fixed-bin-factor-bit-readings.md#what-one-terminal-sign-measures)

Let brackets denote the label inner product normalized by \(1/(U-1)\). The cosine Gram entries are
\[
 \langle c_p,c_s\rangle=
 \begin{cases}
 (U/2-1)/(U-1), &p=s,\\
 -1/(U-1), &p\ne s.
 \end{cases}                                                    \tag{1}
\]
Indeed, on the full half grid \(0\le h<U\), expand the product into the two cosines with integer frequencies \((p-s)/2,(p+s)/2\) relative to that grid. Neither frequency is zero modulo \(U\) for distinct candidates. For equal candidates the zero frequency contributes \(U/2\) to the unnormalized inner product and the frequency \(p\) contributes zero. Removing \(h=0\) subtracts one in every case. As a consequence, extension by zero at \(h=0\) and Bessel's inequality give, for any function \(g\) on admitted labels,
\[
 \sum_{p\in\mathcal C}|\langle g,c_p\rangle|^2
 \le \frac{U}{2(U-1)}\langle g,g\rangle.                         \tag{2}
\]

For any \(m\) draws, condition on their label tape and the decoder's independent coins. At most \(2^m\) sign strings are possible, and each string is decoded to at most one candidate. Hence the probability of identifying uniform \(p\) is at most \(\min(1,2^m/J)\). Conversely, when \(A_p\ge1/3\), the score \(m^{-1}\sum_i B_i c_s(H_i)\) has expectation at least \(1/8\) for \(s=p\) and nonpositive expectation for all other \(s\). Hoeffding's inequality and a union bound give simultaneous score errors below \(1/32\) with probability at least \(1-\varepsilon\) using \(O(\log(2J/\varepsilon))\) records. Evaluating the cosines with fixed small absolute error costs polynomial work in \(\log U\) per score term. Thus exhaustive scoring needs \(\Theta(\log J)\) signs at constant confidence, and its bit work is proportional to \(J\) up to logarithmic factors when \(J\le U\). This separates information per sign from decoding work.

The quarter-scale conclusions take \(n=\log N\), \(Q=n^{1/4}(\log n)^{3/4}\), \(U=\exp(\Theta(n))\), and \(J=\exp(\Theta(n))\). They apply with narrower candidate sets if the displayed finite bounds still tend to zero.

## Statistical queries on short tuples

A query chooses a bounded test \(g\in[-1,1]\) of \(k\) fresh records and receives an answer within tolerance \(\tau>0\) of its expectation. The test may inspect every label and sign in the tuple. Relative to the null law on \(k\) records, the likelihood of tone \(p\) is
\[
 L_p=\prod_{i=1}^k(1+A_p B_i c_p(H_i)).
\]
Independence and fair signs under the null give the Gram entry
\[
 \mathbb E_0[(L_p-1)(L_s-1)]
 =(1+A_pA_s\langle c_p,c_s\rangle)^k-1.
\]
The diagonal is at most \((3/2)^k-1\). With \(p\ne s\), equation (1) and \(1-(1-x)^k\le kx\) for \(0\le x\le1\) bound the absolute entry by \(k/(U-1)\). The operator norm of this symmetric Gram matrix is therefore at most
\[
 D_k=(3/2)^k-1+(J-1)k/(U-1).
\]
The Gram bound is also the squared operator norm bound for taking inner products of a test function against the centered likelihoods. Because \(\|g\|_{2,0}\le1\),
\[
 \sum_{p\in\mathcal C}|\mathbb E_p g-\mathbb E_0g|^2\le D_k .    \tag{3}
\]

Feed an adaptive decoder exact null answers and freeze its independent random coins. Only \(D_k/\tau^2\) candidates can make a given query's null answer invalid. Take the union over the queries on that null path. An allowed oracle for each candidate replies with the null answer whenever it is valid, and its actual expectation otherwise. For candidates outside the union, the decoder follows the null path and produces a common output. If the decoder returns one candidate, its success over the uniform prior against that allowed oracle is bounded by
\[
 \min\left(1,\frac{1+\sum_j D_{k_j}/\tau_j^2}{J}\right),
\]
using any uniform bound on the sum over the null paths. Averaging the bound over the independent coins includes randomized adaptive queries. For \(k_j=O(Q)\), at most \(\exp(O(Q))\) queries and inverse tolerances \(\tau_j^{-1}\le\exp(O(Q))\), the bound is \(\exp(-\Omega(n))\). The tolerance model allows the indicated oracle answers. It places no restriction on a decoder that directly computes an arbitrary function of its passive data.

## Bounded degree in all observed signs

Take \(m\) passive records. For each full label tuple a function of the observed signs has a Walsh expansion on \(\{-1,1\}^m\). Its sign degree is the greatest cardinality of a subset in that expansion. Coefficients may be arbitrary functions of all the labels. Write \(L=(1/J)\sum_p L_p\) for the uniform-mixture likelihood and \(L_{\le d}\) for its projection onto sign degree at most \(d\) under the null. Expanding the product for each \(L_p\) and taking the squared norm of the Walsh coefficients gives the exact identity
\[
 \|L_{\le d}-1\|_{2,0}^2
 =\frac{1}{J^2}\sum_{j=1}^d\binom mj
        \sum_{p,s\in\mathcal C}(A_pA_s\langle c_p,c_s\rangle)^j. \tag{4}
\]
The expectations of the products of label functions factor because the labels are independent under the null. The diagonal contribution is at most \(S_d/J\), where \(S_d=\sum_{j=1}^d\binom mj 2^{-j}\). Odd off-diagonal contributions are nonpositive. The absolute sum of the remaining off-diagonal contributions is at most \(e^x-1-x\), where \(x=m/(U-1)\), by bounding the binomial terms by \(x^j/j!\) for \(j\ge2\). Hence
\[
 \|L_{\le d}-1\|_{2,0}^2\le S_d/J+e^x-1-x.                    \tag{5}
\]
For \(m=\exp(O(Q))\) and \(d=o(n/Q)\) the right side is \(\exp(-\Omega(n))\). Every statistic of degree at most \(d\) and bounded null \(L_2\) norm then has exponentially small expectation difference between the mixture and the null, by orthogonality of the projection and Cauchy–Schwarz.

The same expansion gives a direct identification bound. Suppose \(f_p\) is the decoder's probability of outputting \(p\) as a function of the raw transcript, with \(0\le f_p\le1\), \(\sum_p f_p\le1\), and each \(f_p\) of sign degree at most \(d\). For each candidate separately, \(\|(L_p)_{\le d}-1\|_{2,0}^2\le S_d\) by (1). Also \(\sum_p\|f_p\|_{2,0}^2\le1\). Therefore
\[
 \frac1J\sum_p\mathbb E_p f_p
 \le \frac1J+\frac1J\sum_p\|f_p\|_{2,0}\sqrt{S_d}
 \le \frac1J+\sqrt{S_d/J}.                                    \tag{6}
\]
These bounds concern the final statistic or output probabilities as functions of all the signs. An arbitrary nonlinear postprocessing operation can increase the degree, even if it only consumes statistics that individually have low degree.

## A bounded alphabet per record

Let a public randomized channel take one fresh full record \((H,B)\) to at most \(K\) output symbols. Its output may depend on the sign, and dropping a record can be represented by one output symbol. For a symbol \(z\) write \(w_z(h,b)=\Pr(z\mid h,b)\), \(\pi_z=\mathbb E_0w_z\), and \(g_z(h)=\mathbb E_b[bw_z(h,b)]\), where \(b\) is fair in the last expectation. A symbol with \(\pi_z=0\) also has zero probability under every candidate. Since \(0\le w_z\le1\), one has \(g_z(h)^2\le\mathbb E_b w_z(h,b)\). The candidate probability of \(z\) minus \(\pi_z\) is \(A_p\langle g_z,c_p\rangle\). Equation (2) gives
\[
 \sum_p\chi^2(P_p^Z\mathbin\Vert P_0^Z)
 =\sum_{z:\pi_z>0}\frac{1}{\pi_z}\sum_p A_p^2\langle g_z,c_p\rangle^2
 \le \frac{U}{2(U-1)}K.
\]
Here \(P_p^Z\) and \(P_0^Z\) denote the output laws of the channel. The average over candidates of the total variation distance to the null output is consequently \(O(\sqrt{K/J})\).

This also bounds an adaptive protocol that chooses the next channel before the next draw, using only earlier compressed output and independent coins. Compare the joint laws of the hidden candidate and transcript by changing each draw to the null one at a time. Use hybrids whose already replaced draws form the initial prefix. At the step being replaced, the prefix is independent of the uniform candidate, so averaging the one-record bound costs \(O(\sqrt{K/J})\). The remaining draws are represented in both hybrids by the same stochastic continuation conditional on the current state and candidate. Such continuation cannot increase the variation distance. After \(m\) draws the joint distance is at most \(O(m\sqrt{K/J})\). The wholly null transcript is independent of \(p\). At the quarter scale, taking \(m,K\le\exp(O(Q))\) leaves any identification success at most \(1/J+\exp(-\Omega(n))\).

The protocol model keeps only the compressed output from each record. This argument does not apply when the decoder saves raw labels and combines them across records. It also does not apply when the acquisition changes the physical label law.

## Comparison with explicit broad modular noise

There is a direct comparison to a scalar additive observation at the same large modulus. For this comparison let \(U\) be even and \(L=2U\). Use the orientation \(p\equiv1\pmod4\), replacing \(p\) by \(-p\) modulo \(L\) if needed, with the same cosine and amplitude. The analysis first uses ideal labels uniform on all of \(\mathbb Z/L\mathbb Z\). An admitted half-grid record can be extended to cover labels other than \(0,U\): draw a fair bit \(j\), use \(h+jU\), and multiply the sign by \((-1)^j\). Fill the two missing labels with total probability \(1/U\), assigning any sign there. This gives a uniform full-grid label and costs at most \(1/U\) in variation distance per draw relative to the exact cosine law. The discrepancy is negligible over \(\exp(O(Q))\) such records.

Consider the scalar law \(Y=pH+E\pmod L\) with uniform \(H\) and independent additive noise
\[
 \Pr(E=e)=\frac{1+\lambda\cos(2\pi e/L)}{L},\qquad 0\le\lambda\le1.
                                                                    \tag{7}
\]
A sign generated with conditional mean \(\cos(2\pi Y/L)\) then has mean \((\lambda/2)\cos(2\pi pH/L)\) given \(H\), by summation over \(E\). Thus (7) supplies a cosine sign at constant contrast when \(\lambda\) is a positive constant.

Conversely, start from a full-grid cosine sign of amplitude \(A\) and choose one of two branches fairly. In the cosine branch keep the label and sign and draw \(Y\) with mass \((1+B\cos(2\pi Y/L))/L\). In the sine branch put \(H'=H-L/4\) and flip the sign to \(B'=-B\), then draw \(Y\) with mass \((1+B'\sin(2\pi Y/L))/L\). The identity \(\cos(2\pi p(H'+L/4)/L)=-\sin(2\pi pH'/L)\) uses the chosen orientation. Each branch label is uniform. Conditional on that label, the average of the two output masses is
\[
 \frac{1+(A/2)\cos(2\pi(Y-pH')/L)}{L},
\]
where \(H'\) denotes the emitted label on either branch. This is (7) with \(\lambda=A/2\). A uniform proposal with a ceiling of twice its mass samples each branch in two proposals on average. For exact coins one can compare random bits to certified trigonometric enclosures. The unresolved comparisons at precision \(t\) have probability \(O(2^{-t})\), giving expected polynomial bit work in \(\log L\).

The comparison loses a constant factor in contrast in each direction. Reducing only \(Y\) modulo any proper divisor of \(L\) makes the additive noise uniform modulo that divisor, since its first Fourier harmonic sums to zero in each class. This remains true when the full \(H\) is retained. The broad-noise comparison supplies no small-error lattice decoder or computational hardness claim.

## Difference from the successful conditional decoders

The controlled-label procedure gets a polynomial-cost decoder given signs at specified addresses. A procedure controlling only the gap between two labels can also suffice, even if their common anchor is random. The existing independent passive-table way of obtaining that gap takes order \(\sqrt U\) draws on the first bit. A separate successful small-grid decoder takes passive labeled signs within a grid the caller has selected in advance. There it can score all the grid frequencies directly and combine the resulting small residues by the Chinese remainder theorem. This asks the source for the appropriate law on each selected grid. Compressed labels from a fixed large passive grid do not supply that law by the restriction above. [Controlled addresses and gaps](fixed-bin-factor-bit-readings.md#a-fixed-list-that-distinguishes-the-factor) · [Selected-grid decoder](balanced-one-bin-readings-for-all-semiprime-ratios.md)

As a finite check, direct cosine sums for \(5\le U<100\) compared 80,844 Gram entries to (1), with maximum floating-point discrepancy about \(1.2\cdot10^{-14}\). The geometric-sum proof establishes the exact formula at all widths. The unrestricted passive decoding cost and acquisition of the informative signs from the public integer remain open in this analysis.
