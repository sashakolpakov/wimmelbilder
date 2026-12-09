# Finding factor pairs visible to a written feature program

The [modular shell theorem in morerumor](../morerumor/CERTIFIED_SHELL_PREPARATION.md#a-modular-alternative-when-only-prefix-histograms-are-available) finds a label and a realizing record when some linear combination of the supplied features puts appreciable squared weight on that label. Its modular version asks for feature Gram matrices on small-prime residue bins and physical prefixes. Here those matrices can be **computed for the integer label \(XY\)** from the written operand digits and a common-order matrix program. The proof gives costs for a named target, for obtaining all sufficiently visible products, and for sampling without selecting a feature direction.

## The arithmetic input and the measured quantity

Each legal physical word gives one pair of positive integer operands of at most \(L\) bits, with binary registers read in a common fixed order, each digit once. A written guard handles the permitted ranges, pins and restrictions. Disjoint binary prefix decompositions of individual intervals work in any digit order. Joint binary equations with \(b\) independent rows can use \(2^b\) syndrome states. For a split of a supplied composite \(N\), restrict both operands to be proper. In a common product search over many labels, requiring both operands to be at least two ensures that any pair witnesses a proper split of its product.

The feature column \(f(w)\in\mathbb Z^p\) is the transpose of a row produced by a written layered integer matrix product with transitions selected by the word. Use
\[
       A=\sum_w f(w)f(w)^\top,\qquad T_z=\sum_{XY=z} f(w)f(w)^\top,\qquad
       \rho_z=\sup_{a^\top A a>0}\frac{a^\top T_z a}{a^\top A a}.
\]
If \(A=0\), the bank detects no target. Otherwise put \(k=\operatorname{rank} A\). Gaussian elimination selects \(k\) output coordinates with positive definite principal Gram matrix. Every other output coordinate, viewed as a function on legal words, is a rational linear combination of the selected ones. We can use the resulting \(k\)-dimensional features and invertible \(A\) without changing \(\rho_z\). The Gram matrices and inverses throughout use exact rational arithmetic. [Input model and intended operand guards](finding-factor-pairs-by-the-integer-span-of-false-readings.md)

For a prime \(\ell\) and a decision prefix \(u\), compute
\[
         H_{\ell,j}(u)=\sum_{\substack{w\succeq u\\XY=j\bmod\ell}} f(w)f(w)^\top .
\]
Two copies of the same program on each **shared physical digit** produce the tensor square, whose output entries are the Gram contributions. Sum the propagated rows by control state. In addition to the legal-word guard retain \(X\bmod\ell,Y\bmod\ell\), updating the residue of the correct operand by its written binary place value. Multiplying the two terminal residues selects a bin. This costs polynomial bit work in the written widths, input bit lengths, guard size, \(L\) and numerical \(\ell\). Summing over up to \(2^{2L}\) words adds at most \(2L\) bits beyond bounds on individual products. The unbinned Gram \(A(u)\) is obtained by the same calculation. Every prefix can be recomputed from the constrained input. Sampling a physical word or evaluating \(f\) at just one word would be a different interface.

## An approximate Gram matrix that suffices for an exact witness

Take \(t\) distinct primes and write \(\delta=2L/t<1\). They may be chosen of numerical size \(\operatorname{poly}(t+1)\) by a deterministic sieve. Indeed the largest binomial coefficient at an even integer \(B\) gives \(B^{\pi(B)}\ge\binom B{B/2}\ge2^B/(B+1)\) by bounding prime valuations, so \(B=O((t+1)^2)\) suffices. For a label \(0\le z<2^{2L}\) form
\[
        C_z(u)=t^{-1}\sum_\ell H_{\ell,z\bmod\ell}(u).
\]
Every word of product \(z\) is counted at all primes. A different product can agree at at most \(2L\) primes, since its nonzero difference from \(z\) has absolute value below \(2^{2L}\). Consequently for **every** direction and prefix the matrices in positive-semidefinite order satisfy
\[
         T_z(u)\ \preceq\ C_z(u)\
               \preceq\ T_z(u)+\delta(A(u)-T_z(u)).
\]
The upper and lower bounds compare quadratic forms relative to the full prefix Gram. For the positive error matrix this gives \(|(C_z-T_z)_{ij}|\le\delta\sqrt{(A-T_z)_{ii}(A-T_z)_{jj}}\) at the root. An error guarantee relative to the sparse target Gram itself would require additional information.

For a rational requested visibility \(0<\eta\le1\), choose \(t\) so \(\delta\le\eta/4\). On a named target test the rational symmetric matrix \(C_z-(3\eta/4)A\) for a positive direction. Symmetric elimination gives such a rational vector if it exists. A positive diagonal entry provides one immediately. Eliminate a negative diagonal pivot by congruence and lift a positive direction of the remaining form. When all diagonals are zero, a nonzero off-diagonal entry gives a positive signed sum of its two coordinate vectors. Standard exact elimination and minor bounds keep this calculation polynomial in the written bit lengths. If \(\rho_z\ge\eta\), the test succeeds. Every success implies \(\rho_z>\eta/2\) by the displayed upper bound. Fix the positive direction \(a\) and descend by the prefix scores
\[
                  a^\top(C_z(u)-(3\eta/4) A(u))a .
\]
Parent scores are sums of their child scores. A positive score can be followed to a singleton. On a wrong-product singleton its multiplier is at most \(\delta-3\eta/4<0\), times a nonnegative square. The returned word therefore has the desired product, verified by ordinary multiplication. No approximate value is rounded to a factor. All primes, failed tests and prefix contractions are charged. This is a deterministic test with two thresholds; failure rules out \(\rho_z\ge\eta\) on this bank.

## Acquiring every visible product without scanning the product range

The following interpolation and signed-prefix decoder is the modular construction of the sibling theorem, here with the physically computed \(H_{\ell,j}\). Set \(K=\lceil k/\eta\rceil\), \(D=2K\), \(U=2^{2L}\), and \(t=16(K+1)(2L+1)\). At each prime retain bins with \(\operatorname{tr}(A^{-1}H_{\ell,j})\ge\eta\). The traces are nonnegative and sum to \(k\), so the prime list has size at most \(K\). If a product has \(\rho_z\ge\eta\), every one of its residues survives, because its sub-Gram lies below the corresponding bin Gram. One justification for the trace test is that the largest eigenvalue of the whitened positive matrix is bounded by its trace. Only rational traces are computed.

Write \(P\) for the product of the primes. On the unscaled coefficients of polynomials \(F\in\mathbb Z[Z]\) of degree at most \(D\), impose \(F(j)=0\bmod\ell\) for every retained residue at \(\ell\). These linear congruences give a full-rank lattice of index at most \(P^K\). Scale coordinate \(i\) by \(U^i\) **after** imposing the congruences. The determinant is at most \(U^{D(D+1)/2}P^K\). Lattice reduction with the usual LLL bound supplies a nonzero polynomial satisfying
\[
      \max_{0\le z<U}|F(z)|\ \le\
      \sqrt{D+1}\,2^{D/4} U^{D/2} P^{K/(D+1)}\ <\ P .
\]
For the strict inequality, \(K/(D+1)<1/2\), \(\log_2P\ge t\), and \(\log_2\sqrt{2K+1}\le K\). The first three factors cost at most \(K+K/2+2LK\) bits in their logarithm. Evaluation at any product passing every list is divisible by \(P\), so it must be an integer root. Normal forms for the written congruences, LLL and polynomial factorization over the rationals have polynomial bit cost in the stated numerical \(K,L,t\) and the written inputs. In particular \(\log P=O(t\log(t+1))\). [Sibling interpolation proof](../morerumor/CERTIFIED_SHELL_PREPARATION.md#a-modular-alternative-when-only-prefix-histograms-are-available) · [Lenstra, Lenstra and Lovász](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Lovasz/LovaszLenstraLenstrafactor.pdf) · [CRT list-decoding background](https://web.cs.ucla.edu/~sahai/work/web/2000%20Publications/GSS00.pdf)

Find all integer roots in the range and apply the preceding signed matrix test and prefix descent to each. There are at most \(2K\) candidates. Every product with \(\rho_z\ge\eta\) is reported with a legal factor pair. Every reported product has \(\rho_z>\eta/2\). Products in the interval between thresholds may be returned. Since the target can be supplied in the factoring application, the shorter named-target calculation already suffices there. The full list describes the reach of one fixed feature program.

## Sampling without a supplied direction

There is also a classical sampling interpretation. For the compressed invertible Gram matrix use the leverage law
\[
        \Pr(w)=\frac{f(w)^\top A^{-1} f(w)}{k}.
\]
The probabilities sum to one. Exact prefix masses are given by \(\operatorname{tr}(A^{-1}A(u))/k\). Equivalently, the nonnegative integer weight \(f(w)^\top\operatorname{adj}(A)f(w)\) has total \(k\det A\). Draw a uniform integer below that total by bit rejection and descend using the corresponding integer prefix sums. This prices precision, normalization and the fresh random bits. The success probability for a specified \(z\) is exactly \(\operatorname{tr}(A^{-1}T_z)/k\ge\rho_z/k\). Thus a direction assigning appreciable squared mass to a factor can be exploited without first learning that direction. For fixed data the sum of \(\rho_z\) over distinct products is at most \(k\), again by traces. A family using the same bank and operand domain on every target can have at most \(k/\eta\) products with visibility at least \(\eta\).

The all-input question is whether data computable from each \(N\) supply a proper-factor domain and a program with sufficiently large \(\rho_N\). Written dimensions, guard states, bit lengths, and \(1/\eta\) all bounded by \(\exp(O(Q_N))\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), suffice for the measured algorithms. This condition can tolerate nonzero, individually larger, or numerous readings at false pairs, provided some direction has the required fraction of its total squared weight on true pairs. A randomized search for such programs must also pay for unsuccessful programs, with a per-input success law. Exact norm preservation for a supplied dictionary does not establish this arithmetic fraction. The missing bound applies at each composite that the factorization procedure needs to split.
