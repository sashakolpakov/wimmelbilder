# Support of sparse phases in independent quadratic features

Let \(p\) be an odd prime. On disjoint blocks \(X_i\), drawn independently and uniformly from finite-dimensional vector spaces over \(\mathbb F_p\), supply surjective scalar affine quadratics \(Q_i\), \(1\le i\le d\). Write \(Y_i=Q_i(X_i)\) and \(e_p(t)=\exp(2\pi i t/p)\). For a Fourier polynomial
\[
          F(y)=\sum_{a\in A} c_a e_p(a\cdot y),\qquad |A|=S\ge1 ,
\]
suppose the frequency vectors are distinct and the complex coefficients nonzero. Then
\[
                         \Pr[F(Y)\ne0]\ \ge\ S^{-2}.                 \tag{1}
\]
The exponent and constant are sharp even at the single prime \(p=3\). With written Gaussian-rational coefficients and an optional affine constant in each phase, there is an exact uniform sampler on the nonzero support in the **original input blocks**, in at most \(S^2\) expected trials and polynomial expected bit work. The result concerns a sparse sum of harmonics of shared independent scalar features. General lists of correlated quadratic phases can have different interactions.

## The measure of one quadratic level set

For any surjective scalar affine quadratic \(Q\) on a uniform block \(X\), and any set \(E\subseteq\mathbb F_p\) of size \(s\),
\[
                         \Pr[Q(X)\in E]\ \ge\ (s/p)^2 .              \tag{2}
\]
Diagonalize the symmetric quadratic matrix over \(\mathbb F_p\). If the linear part is nonzero on the radical, conditioning on the other coordinates leaves a uniform affine-linear coordinate in \(Q\); its output is uniform. Otherwise complete the squares in the nondegenerate coordinates. Rank zero then gives a constant, and rank one gives only \((p+1)/2\) values, so surjectivity requires rank at least two in this case.

In rank at least two, condition on all coordinates except two nondegenerate diagonal coordinates. Up to nonzero scalar, change of variables and translation of the target, their form is either \(uv\) or \(u^2-\nu v^2\) for a nonsquare \(\nu\). In the split case the level counts are \(2p-1\) at zero and \(p-1\) at each nonzero value. Any \(s<p\) levels contain at least \(s(p-1)\ge s^2\) points; all \(p\) levels contain \(p^2\). In the anisotropic case the form is the norm from \(\mathbb F_{p^2}\). Its zero fiber is a singleton and its other fibers have size \(p+1\), since the power \(p+1\) on the cyclic multiplicative group has kernel of that size and image \(\mathbb F_p^\times\). For \(1\le s\le p\) the smallest union contains \(1+(s-1)(p+1)\ge s^2\) points, with difference \((s-1)(p-s)\). These estimates hold for every translate of \(E\), so averaging back over the remaining coordinates proves (2). This is a statement about one feature.

## Induction on the number of features

A nonzero one-variable Fourier polynomial \(P\) with \(t\) nonzero harmonics has at least \(p/t\) nonzero values. Indeed Parseval and Cauchy–Schwarz give \(\|P\|_\infty^2\le t\,\mathbb E_{\rm unif}|P|^2\). Equation (2) applied to its support gives \(\Pr[P(Y_i)\ne0]\ge1/t^2\).

Group the terms of \(F\) by their last-coordinate frequency \(b\), obtaining \(t\) coefficient polynomials \(F_b\) in the first \(d-1\) features. Each is a nonzero Fourier polynomial, since its frequency vectors are distinct on these coordinates. Choose one with \(s_b\le S/t\) terms. By induction this coefficient is nonzero with probability at least \(s_b^{-2}\); the base in dimension zero is a nonzero constant. Conditional on any such realization, the last-coordinate polynomial has at least one and at most \(t\) nonzero coefficients. The last block retains its original independent law, giving conditional survival at least \(1/t^2\). Multiplication proves (1). The proof does not assert (2) for arbitrary sets of joint feature values.

For equality, take \(d\) independent two-dimensional blocks with \(Q_i=u_i^2-\nu v_i^2\) and set
\[
            F(y)=p^{-d}\sum_{a\in\mathbb F_p^d}e_p(a\cdot y).
\]
This nonnegative function is the indicator of \(y=0\). Each feature has a unique input at zero. Thus \(S=p^d\) and the input support has measure \(p^{-2d}=S^{-2}\).

## Exact support sampling

The input can present repeated frequency vectors and terms \(c_j e_p(a_j\cdot y+d_j)\). Group vectors first. Each grouped coefficient is a Gaussian-rational linear combination of \(p\)-th roots, whose vanishing is tested exactly as follows. Accumulate the coefficient total at each written exponent modulo \(p\). The sum is zero precisely when all \(p\) bucket totals agree, including unwritten buckets with total zero. Indeed the minimal polynomial of \(\zeta_p\) over \(\mathbb Q(i)\) is \(1+T+\cdots+T^{p-1}\): the \(p-1\) distinct conjugates fixing \(i\) follow from CRT modulo \(4p\). A dictionary with at most as many occupied buckets as terms suffices even for a binary large prime. If every grouped coefficient vanishes, the support is empty; otherwise the active list has length at most the input list length. Surjectivity and independence also imply that each possible feature tuple is attained.

Draw all input coordinates uniformly. Evaluate the exponents, apply the same exact bucket test to the written terms at that input, and keep it if the result is nonzero. Equation (1) bounds the expected trial count. Uniformity on the input support follows from rejection of uniform input words, including every point of each retained fiber. Modular quadratic evaluation, dictionary arithmetic and rational summation have polynomial bit cost in the list, block dimensions, coefficient lengths and \(\log p\). Positivity of \(F\) is unnecessary for this support sampler. [General affine phase identity testing and nonzero witnesses](identity-testing-and-witnesses-for-affine-quadratic-phase-sums.md)

## Nonsurjective features at a fixed prime

An affine quadratic of rank one whose linear part vanishes on the radical misses field elements, so (2) fails there. There is still a polynomial bound with an exponent depending on \(p\) for independent scalar quadratic features, whether or not they are surjective. Each attainable feature value has probability at least \(p^{-2}\), by the level counts above in rank at least two, and by the univariate square count, uniform law or constant law in the remaining cases.

More generally suppose each attainable feature atom has probability at least \(u_0>0\). For \(S\) written harmonics with nonzero restriction to the joint feature image, the support probability is at least \(S^{-a}\) for \(a=\log(1/u_0)/\log(p/(p-1))\). Induct on the feature count. If every attainable last-coordinate slice is nonzero as a function on the earlier feature image, each has a representation with at most \(S\) terms and the bound follows by averaging. Otherwise fix an identically zero slice \(y_0\) and choose the most frequent last-coordinate label \(b\) among the written terms. At any other slice \(y\), subtract \(e_p(b(y-y_0))\) times the zero slice. This deletes at least \(S/p\) terms and leaves the same restricted function. Some nonzero slice has mass at least \(u_0\), and its conditional survival by induction is at least \([S(1-1/p)]^{-a}\); the choice of \(a\) gives the claim. For rank-one square features alone one can take \(u_0=1/p\). This fixed-prime argument uses a nonzero restriction as its premise; for the surjective case the deterministic grouping test above establishes that premise directly.

The support question and the independent-feature formulation arose in discussion with ROOT.

## Prime powers and arbitrary odd moduli

The sharp \(S^{-2}\) theorem and the exact support sampler extend to every odd binary modulus \(n>1\) when each scalar quadratic is surjective on its free input block over \(\mathbb Z/n\). We first prove the one-feature statement over \(D=p^e\). If \(P\) is a nonzero \(t\)-term Fourier polynomial on \(\mathbb Z/D\), then
\[
                         \Pr[P(Q(X))\ne0]\ge 1/t^2.                  \tag{3}
\]
Here \(t\) counts distinct nonzero-coefficient harmonics. The case \(e=1\) was proved above, and a single harmonic is nonzero everywhere.

Consider the reduction of \(Q\) modulo \(p\), which is surjective. A regular input modulo \(p\) is one with nonzero gradient. Given this input, \(Q(X)\) is uniform throughout its output class modulo \(p\): at each lift one nonzero derivative determines one new input digit for any prescribed output digit, while all other new digits are free. If the linear part on the radical is nonzero, every output has \(p^{r-1}\) regular inputs for a block of dimension \(r\). If the quadratic part contains a hyperbolic plane, each output has at least \((p-1)p^{r-2}\) regular inputs, by fixing the remaining coordinates and counting regular solutions of \(uv=c\). This case includes all ranks at least three: a nondegenerate binary plane represents every field value by the preceding counts, so adjoining a third nondegenerate coordinate gives a nonzero isotropic vector. Pair it with a vector of nonzero polar pairing, then subtract a multiple of the isotropic vector to make the partner isotropic. In both regular-input cases the full output law dominates \((1-1/p)\) times Haar measure pointwise. Since ordinary Fourier uncertainty holds on every finite cyclic group by the same Cauchy–Schwarz proof, the survival probability is at least \((1-1/p)/t\ge1/t^2\) for \(t\ge2\).

The remaining surjective reduction has centered anisotropic rank two and zero radical linear part. After an invertible affine change of input coordinates modulo \(p\), its output is \(c_0\) plus a nonzero scalar times a binary norm. Lift this coordinate change invertibly modulo \(D\). Every output digit \(c\ne c_0\) has mass \((p+1)/p^2\), and the higher output digits are uniform there, since all its preimages are regular. The digit \(c_0\) has probability \(1/p^2\), and forces the first two input digits to zero in these centered coordinates. Write those coordinates as \(p z_1,p z_2\), leaving the other coordinates free. Choose an integer lift of \(c_0\). All polynomial coefficients of \(Q(pz_1,pz_2,\ldots)-c_0\) are divisible by \(p\), because the mod-\(p\) polynomial in these coordinates has the displayed binary norm form. Dividing by \(p\) gives an affine quadratic \(Q'\bmod p^{e-1}\). Its input variables are independent uniform residues modulo \(p^{e-1}\): this holds directly for \(z_1,z_2\), and the unused top digits of the other coordinates do not enter \(Q'\). Every \(c_0+pz\) is attained in the forced cell by surjectivity of \(Q\), so \(Q'\) is surjective. The conditional output over the exceptional digit is therefore \(c_0+pQ'\).

Group the frequencies of \(P\) by their reductions \(a\bmod p^{e-1}\), giving \(g\) groups with sizes \(r_a\). On the output digit \(w=c+pz\), the local frequency \(a+p^{e-1}b\) contributes the phase \(e_D(ac)e_{p^{e-1}}(az)e_p(bc)\). Pick a group with \(r_a\le t/g\). Its coefficient at frequency \(a\) in the restricted polynomial in \(z\) is nonzero on \(h\) digits \(c\), where \(h\ge p/r_a\ge pg/t\) by field Fourier uncertainty on its distinct \(b\)'s. On every such digit the restricted polynomial is nonzero with at most \(g\) frequencies.

If \(h\ge2\), at least \(h-1\) of these digits are regular. Under their conditional uniform high digits, the restriction survives with probability at least \(1/g\). The total survival is at least \((h-1)(p+1)/(p^2g)\ge(p+1)/(2pt)\ge1/t^2\) for \(t\ge2\). If \(h=1\), the chosen smallest group must have all \(p\) frequencies, so \(t=pg\). Its surviving digit has mass at least \(1/p^2\). There the conditional survival is at least \(1/g^2\), by induction on \(e\) in the exceptional cell, or by ordinary Fourier uncertainty in a regular cell. This proves (3).

For odd \(n\), write each \(Q_i\) in the proof in CRT coordinates over its whole prime powers \(D\). Each local feature is surjective on its own independent uniform block. A frequency \(a\) of \(F\) gives the tuple of local frequencies \((n/D)^{-1}a_i\bmod D\) over all feature and prime-power indices. Distinct original frequency vectors remain distinct as tuples. Apply the earlier induction on the number of features to this enlarged list of independent scalar axes, using (3) on each axis. This proves the same \(S^{-2}\) lower bound with no dependence on the number or exponents of the prime factors.

The sampler works directly modulo \(n\). Use the deterministic affine phase identity test to check whether the input support is empty. At each uniform input, specialize every phase to its written constant there and apply the same test to decide membership in the support. Neither operation requires the factors of \(n\). Equation (3) and the tensor argument bound the expected number of trials by \(S^2\). [Identity testing over an unfactored odd modulus](identity-testing-and-witnesses-for-affine-quadratic-phase-sums.md)

The singular-digit recursion and its sharp Fourier grouping were developed with ROOT.
