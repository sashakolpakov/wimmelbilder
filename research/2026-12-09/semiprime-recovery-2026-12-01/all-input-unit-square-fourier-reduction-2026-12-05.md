# An all-input unit-square Fourier reduction

This note extends the completed semiprime spatial-source calculation to odd composites with any number of distinct prime factors and with repeated prime powers. The extension is an exact finite Fourier identity. It supplies a public signed spatial source and proves a constant probability of a proper divisor under its normalized Fourier-power law. **It does not supply a classical algorithm for drawing from that Fourier-power law.** Consequently it does not establish an \(L_N[1/4,O(1)]\) factoring algorithm.

The prior [fixed-bin source](fixed-bin-factor-bit-readings.md) and [balanced-period reduction](balanced-period-fourier-reduction.md) already distinguish signed spatial records from a positive spectral draw. That distinction is retained here. The balanced-period theorem concerns a particular single-character signal and its masks. It does not, by itself, provide the sampler hypothesized below for sums of characters.

## 1. The public source and the exact statement

Suppose \(N\) is an odd nonsquare integer with at least two distinct prime factors. Write, for the proof only,
\[
 N=\prod_{i=1}^{\omega}p_i^{e_i},\qquad G=(\mathbb Z/N\mathbb Z)^\times,
 \qquad \varphi=|G|.
\]
The source does not use these factors, their exponents, \(\omega\), or \(\varphi\). Choose a unit \(d\) whose Jacobi symbol \((d/N)\) is \(-1\). Let \(A_d\) be the distribution of \(d^bR^2\), where \(R\) is uniform in \(G\) and \(b\) is a fair bit. Let \(U\) be uniform in \(G\). Define a real feature on \(\mathbb Z/N\mathbb Z\) by
\[
 f_d(x)=N\bigl(\Pr(A_d=x)-\Pr(U=x)\bigr).
\tag{1}
\]
Its signed spatial records are available without evaluating \(f_d\) at a prescribed point: choose a fair arm, use an \(A_d\) draw with weight \(+2\) or a \(U\) draw with weight \(-2\). If the returned record is \((X,W)\), then
\[
 \mathbb E[W\,\mathbf1_{X=x}]=f_d(x)/N.
\tag{2}
\]
The parameter \(d\) is fixed throughout one invocation using this feature. Each spatial record uses fresh coins.

Use the length-normalized additive transform
\[
 \widehat f(k)=\frac1N\sum_{x\bmod N}f(x)e^{-2\pi i kx/N},
 \qquad
 \mathcal P_f(k)=\frac{|\widehat f(k)|^2}{\sum_{j\bmod N}|\widehat f(j)|^2}.
\tag{3}
\]
The denominator is positive for the source above. Under the exact law \(\mathcal P_{f_d}\),
\[
 \Pr\bigl(1<\gcd(k,N)<N\bigr)\ \ge\ \frac23.
\tag{4}
\]
If \(N\) is not squarefree, the probability in (4) is exactly one. These statements hold for every eligible fixed \(d\), not merely on average over naming units. A draw at total-variation distance at most \(1/12\) from (3) has proper-divisor probability at least \(7/12\).

The next sections prove this statement, including the normalizations and the repeated-prime case. The only hypothetical operation in the eventual complexity consequence is the draw from (3), with precisely the access in (2) or its public arithmetic description.

## 2. Character expansion, without enumerating characters

For each \(p_i\), let \(\chi_i\) be the Legendre character on units reduced modulo \(p_i\). For \(S\subseteq\{1,\ldots,\omega\}\), let \(\chi_S=\prod_{i\in S}\chi_i\) on \(G\), extended by zero off \(G\). The quadratic characters on \(G\) are exactly these \(2^\omega\) characters. Indeed an odd prime-power unit group is cyclic and has exactly two characters of order dividing two; the Chinese remainder theorem takes their products. Equivalently, the square subgroup \(G^2\) has index \(2^\omega\), and the displayed characters are the character group of \(G/G^2\).

Because \((d/N)=-1\), the unit \(d\) is not a square. Thus \(G^2\) and \(dG^2\) are distinct cosets, and their union is the subgroup \(H=\langle G^2,d\rangle\). The map \(R\mapsto R^2\) has the same number of preimages at every element of \(G^2\), so \(A_d\) is uniform on \(H\). Orthogonality in the finite elementary abelian group \(G/G^2\) gives
\[
 \Pr(A_d=x)=\frac1\varphi
 \sum_{S:\chi_S(d)=1}\chi_S(x).
\]
Subtracting the uniform-unit law removes the empty subset. Put
\[
 \mathcal S_d=\{S\ne\varnothing:\chi_S(d)=1\},\qquad
 J=|\mathcal S_d|=2^{\omega-1}-1.
\]
The count follows because evaluation at a nonsquare \(d\) is a nontrivial character of the dual elementary abelian group. In particular \(J>0\) when \(\omega\ge2\). Equation (1) becomes
\[
 f_d(x)=\frac N\varphi\sum_{S\in\mathcal S_d}\chi_S(x).
\tag{5}
\]
All these expansions are for analysis. The public source in (2) makes no list of subsets or characters.

The distinct nontrivial characters are orthogonal on \(G\), each of squared norm \(\varphi\). Parseval for (3) therefore gives
\[
 \sum_k|\widehat{\chi_S}(k)|^2=\frac\varphi N,
 \qquad
 \sum_k|\widehat f_d(k)|^2=\frac{NJ}{\varphi}>0.
\tag{6}
\]
It also gives \(\widehat f_d(0)=0\), since every character in (5) is nontrivial. Neither normalizing quantity in (6) is supplied to an algorithm for free.

## 3. Averaging for the proof, not averaging away the signal

For a unit \(a\), set \(f_{d,a}(x)=f_d(a^{-1}x)\). This just permutes spatial entries and hence preserves their squared norm. In (5), it multiplies the \(S\)-term by \(\chi_S(a)\). Averaging \(|\widehat f_{d,a}(k)|^2\) over uniform \(a\in G\) kills every cross term between different \(S\), by multiplicative-character orthogonality. The denominator in (6) is independent of \(a\), so this calculation is valid for the normalized power as well:
\[
 \mathbb E_a\mathcal P_{f_{d,a}}(k)
 =\frac1J\sum_{S\in\mathcal S_d}
     \frac{|\widehat{\chi_S}(k)|^2}{\varphi/N}.
\tag{7}
\]
Thus the averaged law is an equal mixture of the individual normalized character power laws.

There is no need to implement the averaging to obtain (4). A change of variables in (3) gives
\(\widehat f_{d,a}(k)=\widehat f_d(ak)\). Multiplication by a unit preserves \(\gcd(k,N)\), so the probability of a proper gcd is identical for every \(a\), including \(a=1\). The averaged bound from (7) is therefore a bound for the original fixed feature.

If averaging were used as a sampling construction, \(a\) would have to be fixed throughout each spectral invocation. Redrawing it for every signed spatial record would average (5) to zero before taking Fourier power. That would be a different operation and would not implement (7).

## 4. The prime-power spectra

Fix an odd prime power \(p^e\). The local component of \(\chi_S\) is either the principal unit indicator or the Legendre character, in both cases extended by zero on multiples of \(p\). Both depend only on the residue modulo \(p\). Splitting a residue as \(x=x_0+pt\) shows that its additive Fourier coefficient vanishes unless its local frequency is a multiple of \(p^{e-1}\). At frequency \(p^{e-1}j\), the unnormalized sum is \(p^{e-1}\) times the corresponding sum modulo \(p\).

For the principal unit indicator, the latter sum is \(p-1\) at \(j=0\), and \(-1\) at each nonzero \(j\). After squaring and normalizing, the frequency probabilities are
\[
 \Pr(j=0)=\frac{p-1}{p},\qquad
 \Pr(j=j_0)=\frac1{p(p-1)}\quad(j_0\ne0).
\tag{8}
\]
For the Legendre character, the sum is zero at \(j=0\) and has modulus \(\sqrt p\) at every nonzero \(j\). Hence its normalized law is uniform on \(\mathbb F_p^\times\).

For completeness, the modulus identity uses only elementary character orthogonality. If \(\tau=\sum_x\chi(x)e^{2\pi i x/p}\), then
\[
 |\tau|^2
 =\sum_{t\ne0}\chi(t)\sum_{y\ne0}e^{2\pi i(t-1)y/p}
 =(p-1)-\sum_{t\ne0,1}\chi(t)=p.
\]
Here \(\sum_{t\ne0}\chi(t)=0\), and the change of variables is \(x=ty\). A nonzero frequency merely multiplies the sum by a Legendre sign. This proves the required Gauss-sum identity rather than assuming a square-root cancellation estimate.

The Chinese remainder theorem factors the global transform into these local transforms, with invertible local changes in frequency labels. Such changes do not affect divisibility. The normalized power law of a single \(\chi_S\) is consequently the product of the local laws just described.

If \(N\) is squarefree, its Jacobi character on units is \(\chi_{\{1,\ldots,\omega\}}\). Since \((d/N)=-1\), the full subset does not belong to \(\mathcal S_d\). Every \(S\) in (7) is therefore proper and nonempty. The selected prime coordinates have nonzero frequency. At each missing prime, (8) has nonzero frequency with probability \(1/p_i\). Thus \(\gcd(k,N)\) is never \(N\), and
\[
 \Pr_S(\gcd(k,N)=1)=\prod_{i\notin S}\frac1{p_i}\le\frac13.
\tag{9}
\]
This proves (4) in the squarefree case.

If some exponent \(e_i>1\), every supported global frequency is divisible by
\(N/\operatorname{rad}(N)=\prod_i p_i^{e_i-1}>1\).
For each individual character, \(S\ne\varnothing\) forces a local frequency of valuation exactly \(e_i-1\) at at least one selected prime. Thus the frequency is not zero modulo \(N\), and the gcd is proper. Equivalently, the same support divisibility holds before averaging in (7), and the zero frequency has no mass by (6). This proves the stronger probability-one statement.

The sign condition is essential in (9). If a squarefree semiprime uses a naming unit that is a nonsquare at both primes, its Jacobi symbol is \(+1\), and the only surviving nonempty subset is the full set. Its spectrum has gcd one everywhere. The construction in Section 1 has required sign \(-1\) from the outset.

## 5. The paid spatial description

Uniform units can be drawn by uniform residue trials and gcd tests. In the ideal reference procedure every nonunit is rejected. In the actual procedure a proper gcd immediately supplies a divisor, and residue zero is rejected. Continuing ideal trials therefore cost at least as much as the actual factor-or-record procedure.

For an elementary polynomial expected bound, order the distinct primes increasingly. Since \(p_i\ge i+1\),
\[
 \frac{\varphi(N)}N=\prod_i(1-p_i^{-1})\ge
 \prod_{i=1}^{\omega}\frac{i}{i+1}=\frac1{\omega+1}
 \ge\frac1{1+\log_2N}.
\tag{10}
\]
Thus an ideal exact unit draw takes polynomial expected bit work. The Jacobi character is nontrivial on units precisely when at least one \(e_i\) is odd; that holds because \(N\) is nonsquare. Exactly half of the units have Jacobi symbol \(-1\). Its public search has the same polynomial expected bound, with a factor of two. Jacobi symbols, multiplication, squaring, and gcds use polynomial bit work.

The descriptor consists of \(N,d\) and the fixed record rule (2). It uses only polynomial-size data and bounded signed weights. It provides neither pointwise evaluation of \(f_d\), nor a positive spatial distribution proportional to \(f_d\), nor a Fourier draw. Its potentially large character expansion and unknown normalization are not computed.

If a spectral routine uses this exact signed-record access adaptively, each ideal next record has a uniform polynomial conditional expected production cost. Replacing an ideal rejection by an actual proper-factor exit can only help. Couple their random tapes by continuing the ideal procedure after every such exit: any verified factor eventually found in the ideal run is then either found in the actual run or preceded by an earlier verified factor. This charges failures jointly without asserting a conditional law after censoring out factor exits.

## 6. The precise conditional complexity consequence

Assume a classical routine with the following interface. For every \(N,d\) satisfying Section 1, it takes the public descriptor and exact signed-record access in (2), and returns a residue with total-variation distance at most \(1/12\) from (3). It uses at most \(T(N)\) expected arithmetic bit work and record calls, without a factorization, \(\varphi(N)\), character enumeration, normalization oracle, or an unavailable pointwise-feature oracle. Require a uniform bound
\[
 T(N)\le \operatorname{poly}(\log N)\exp(KQ_N),\qquad
 Q_N=(\log N)^{1/4}(\log\log N)^{3/4},
\tag{11}
\]
for a fixed constant \(K\), with any finite small-input cases handled explicitly. Polynomial expected record-production overhead preserves this scale.

Under this hypothesis, (4) and the total-variation bound give a verified proper divisor with probability at least \(7/12\) per independent call. One can keep the eligible \(d\) fixed and repeat with fresh spectral coins. The expected number of calls is at most \(12/7\). Earlier proper gcd exits count as successes throughout.

For an arbitrary positive integer input \(N\ge2\), remove factors of two, test primality, and test perfect powers by exact integer-root computations and equality checks. These operations have polynomial bit complexity. A perfect power is reduced to its smaller base with its multiplicity retained. Every remaining composite is odd, nonsquare, and has at least two distinct prime factors, so the preceding argument applies. Split by each returned proper divisor and recurse, verifying primality of the final factors and their product. There are \(O(\log N)\) nodes. To see this, let \(\Omega(M)\) count prime factors with multiplicity, for analysis only. A proper split conserves the sum of the active \(\Omega\)-values and increases the number of components; a perfect-power compression strictly decreases that sum. The number of prime leaves is at most \(\Omega(N)\le\log_2N\), so both the binary splits and the unary compressions number \(O(\log N)\). The bound (11), uniform for each fixed recursive input and conditional on its history, gives complete expected work \(\exp(O(Q_N))\).

This is a conditional all-input reduction. A bound only for balanced products of two primes, or only for one hidden-period signal and its masks, does not establish its hypothesis. General-input features (5) may contain many different conductor characters. Their equal-mixture description is an identity for spectral power, not a way to select a component without the required sampler.

## 7. Provenance and verification scope

The semiprime signed-source idea and the distinction between spatial and spectral access are inherited from the two completed notes linked at the start. The new content is the unit-conditioned all-input expansion, the normalization-preserving character average, the repeated-prime calculation, and their conditional recursion statement. The bounded provenance search found no identical completed extension; this is not a claim of literature novelty.

Before this file was written, `continuity_handoff_audit` and `norm_family_hilbert_audit` independently checked the character expansion, all normalizations, local prime-power formulas, unit sampling, and the scope of the hypothetical sampler. Both identified that a random dilation must be fixed during a spectral invocation and that it is unnecessary for the gcd-event bound. One review initially described the Jacobi sign as a correction; the original assignment already used \(-1\), and its \(+1\) example is retained above only as a check of the necessary hypothesis. No \(+1\) draft existed.

The finite calculations use character orthogonality, CRT, the elementary Gauss-sum proof in Section 4, and polynomial exact primality/perfect-power preprocessing. No experimental factoring, source draws, finite Fourier simulations, leading-constant optimization, builds, or stopped-task outputs were used. The missing classical spectral acquisition is still missing. The active quarter-exponent goal is not complete.
