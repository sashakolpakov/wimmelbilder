# Sampling both Fourier signs in a short angular band

For the pairwise-coprime Jacobi factor panels, two free prime coordinates suffice to sample a Fourier frequency in a prescribed arc of length comparable to \(1/\sqrt N\). The draw can have either prescribed coefficient sign, under either the absolute-coefficient or Fourier-power law. More generally, at a fixed nonempty row subset one may prescribe any consistent affine system on the signs at the private primes, including every individual sign. The algorithms are exact and use expected polynomial bit work. The positive and negative contributions to a central angular band can nevertheless both be large. [Pairwise-coprime probe construction and local transforms](https://github.com/sashakolpakov/wimmelbilder/blob/35d88d69ba6a2a7cd0059e91a6d73362dbcba67c/research/2026-12-12-072121-420278Z-hourly-f9ad4ba21541/pairwise-coprime-jacobi-probes-and-common-center-windows.md)

## The measures being sampled

Write \(X=\lfloor\sqrt N\rfloor\), \(T=\lfloor\sqrt N/8\rfloor\), and suppose the panel has \(1\le t\le C\log N\) realized rows \(H_i=R_i b_i c_i\). All \(3t\) indicated components are mutually coprime. Their supplied factorizations have polynomial bit length. Each \(R_i\equiv1\pmod8\), and \(b_i,c_i\in(T,2T]\) are primes equal to five modulo 24. Put \(M=\prod_i H_i\). On \(x\bmod M\) use the real even function
\[
 w(x)=2^{-t}\prod_i(1+\eta_i(x/H_i)),\qquad \eta_i\in\{-1,1\}.
\]
The physical interval will be summed only over odd integers. This convention puts parity in the interval kernel. Use \(e(s)=\exp(2\pi i s)\) and the normalized negative-exponent Fourier transform. The target is the law of \(k\bmod M\) proportional to \( |\widehat w(k)|^a\), with \(a=1\) or \(2\). Except where explicitly treated, condition on a **nonempty** subset \(S\) in the expansion of the product. Private prime frequencies are zero in an absent row and nonzero in an active row, so the supports for different subsets are disjoint. The frequency with empty subset is \(k=0\).

For fixed \(S\), the local frequencies are independent under the unconditioned angular law. At every active private prime \(v\), the frequency is uniform nonzero and its transform is \( (\nu_v/v)/\sqrt v\). Consequently its Legendre sign is exactly fair. All other local coefficients and their signs are computable from the panel. In particular the transform of a whole \(R_i\) is real because its character is even; individual odd prime-power factors can be imaginary. For a prime \(p\) at positive exponent \(e\), the sum of the \(a\)-th powers of the absolute local coefficients equals
\[
 L_{p,e}^{(a)}=
 \begin{cases}
 (p-1)p^{-a/2},&e\text{ odd},\\
 (1-1/p)^a+(p-1)p^{-a},&e\text{ even}.
 \end{cases}
\]
At even exponent the local choices are zero and the \(p-1\) nonzero reduced frequencies, with weights from this second expression. The support in the prime-power frequency space consists of the multiples of \(p^{e-1}\); CRT applies its inverse-cofactor multiplier. The odd exponent gives just the \(p-1\) nonzero reduced choices. [Fourier sampling and the disjoint supports](https://github.com/sashakolpakov/wimmelbilder/blob/ee7d1dfe25dff64fe766986ab41af5a628ffebd1/research/2026-12-12-071530-757910Z-hourly-588e0cf3114e/fourier-sampling-for-the-soft-jacobi-factor-panel.md)

Writing \(A_i=\prod_{p^e\parallel H_i}L_{p,e}^{(a)}\), the unnormalized subset weight is \(2^{-at}\prod_{i\in S} A_i\). Thus a random subset uses independent inclusion probabilities \(A_i/(1+A_i)\). Rejection of the empty subset takes polynomial expected work: for \(a=1\), \(A_i\ge1\) by Fourier inversion at a unit, and for \(a=2\), Parseval gives \(A_i=\varphi(H_i)/H_i\ge1/(1+\log_2 H_i)\). All these choices are exact coins, using unbiased binary bits compared lazily with success probabilities. The displayed algebraic weights can be evaluated to \(b\) absolute bits in work polynomial in \(b\) and the panel size.

## Two primes absorb the angular condition

Let \(B=[\theta,\theta+\delta)\pmod1\) be a rational half-open arc, where \(c_0/X\le\delta\le C_0/X\) for fixed positive constants. In a nonempty \(S\) retain two private primes \(p,q\) from an active row for the last step. Put \(D=pq\). Fix the other frequency coordinates and denote their additive angle by \(\beta\). The full angle is \(\beta+j/D\pmod1\), with \(j=q\nu_p+p\nu_q\pmod D\). In particular
\[
 \nu_p=j q^{-1}\pmod p,\qquad \nu_q=j p^{-1}\pmod q .
\]
The relevant consecutive integers \(j\) start at \(\lceil D(\theta-\beta)\rceil\) and stop just before \(\lceil D(\theta+\delta-\beta)\rceil\). Let \(n\) be their number. Reduction modulo \(D\) covers a wrap without duplication. We have \(n=\delta D+O(1)\asymp T\).

Each prescribed pair of Legendre signs occupies
\[
              \frac{n\varphi(D)}{4D}+O(T^{7/8+o(1)})                 \tag{1}
\]
sites, uniformly over the other coordinates, signs and arc position. Indeed absorb the two inverse-cofactor signs into the targets and expand the pair indicator on units. There are \(n\varphi(D)/D+O(1)\) units by the four-term divisibility count. The two single-prime character sums are \(O(\sqrt T\log T)\) by Pólya–Vinogradov; imposing the other prime's unit restriction removes at most \(O(n/T+1)\) sites. The product character \((j/D)\) is primitive at both primes. The Burgess bound with index two is \(O(n^{1/2}D^{3/16+o(1)})=T^{7/8+o(1)}\). Thus all four cells contain a constant fraction of the sites for sufficiently large \(N\). The constants in the work bound may depend on \(c_0,C_0\). Bounded smaller cases can be enumerated and an empty requested event reported. [Classical Burgess inequality and its hypotheses](https://arxiv.org/pdf/2511.17778)

For a fixed \(S\), encode the \(2|S|\) private signs by bits. Choose a uniform solution \(e\) to the supplied consistent affine constraints over \(\mathbb F_2\) by elimination. This is the exact prior on signs under either exponent \(a\): the private signs are independent fair bits. Sample the other coordinates with these private signs held, using uniform-nonzero proposals with expected two trials per prescribed prime. A required sign of the **full Fourier coefficient** is one affine equation whose right side also uses the nonprivate sign and \(\eta_S\). Sample nonprivate coordinates first in this case. The equation has one independent constraint at every nonzero nonprivate draw, so imposing it preserves their prior distribution.

Choose a uniform \(j\) in the run of \(n\) sites. Reject unless it is a unit and both last signs match the chosen vector. Independently keep the trial with probability
\[
                 \frac{n}{C_1\delta\,\varphi(D)/4}.                    \tag{2}
\]
Here \(C_1=16\) suffices for all sufficiently large inputs, as \(n/(\delta D)=1+O(1/T)\) and \(\varphi(D)/D=1-O(1/T)\). On a rejection restart **all** trial choices, including \(S\) if randomized. The accepted frequencies are recovered by CRT.

To check the law, conditional on the preceding coordinates and signs, the two missing coordinates before imposing the arc are uniform on a sign cell of size \(\varphi(D)/4\). Each retained \(j\) in that cell has proposal probability \(1/n\) times the probability in equation (2), exactly its prior probability divided by \(C_1\delta\). This multiplier is independent of the others, \(S\) and \(e\). By equation (1) the overall acceptance is \(C_1^{-1}(1+O(T^{-1/8+o(1)}))\). All endpoints, signs and thinnings require polynomial bit work. At a single fixed \(S\), the simpler thinning \(n/\lceil\delta D\rceil\) also works. Omitting the thinning in general biases the marginal on the earlier choices.

These statements cover a fixed nonempty \(S\) with any consistent affine sign system, and a random nonempty \(S\) with a prescribed full coefficient sign. More generally they cover affine systems of the same codimension on every retained branch. When codimensions vary, a branch with rank \(r\) receives the additional prior weight \(2^{-r}\); unweighted subset generation alone need not implement that conditioning. For an unconstrained random nonempty subset with its sign prescribed, the sign prior is exactly \(1/2\). Its angular mass of either sign is therefore \(\delta(1+O(T^{-1/8+o(1)}))/2\). The rate of thinned trials gives a relative approximation to this joint probability with \(O(\varepsilon^{-2}\log(1/\xi))\) independent trials at relative error \(\varepsilon\) and failure probability \(\xi\).

If the full law includes the empty subset, let \(u_0=1/\prod_i(1+A_i)\) be its probability. It contributes only a positive atom at angle zero. For example to include that atom when it meets the band and sign, mix the atom proposal of weight \(u_0\) with the nonempty branch of weight \((1-u_0)C_1\delta/2\). Accept the atom immediately; run one thinned trial on the other branch and repeat the mixture on a rejection. These envelope weights give exactly the full conditioned law.

## Size of the two parts in a central band

Take \(B=[-1/(8X),1/(8X))\pmod1\). For the odd physical integers in \(I\subset[1,X]\), let \(W_o\) be their number and \(K_I(z)=\sum_{x\in I,\ x\ {\rm odd}}e(xz)\). Every summand has real part at least \(1/\sqrt2\) on \(B\). If \(W_o>0\), a further coin of probability \(\Re K_I(k/M)/W_o\) therefore gives an exact sign-conditioned draw weighted by the absolute real window contribution, still in expected polynomial time for \(a=1\). The geometric sum on the odd progression permits polynomial-bit evaluation by doubling, including at zero. An accepted point can also be drawn by the equivalent coin that first chooses one of the \(W_o\) odd sites uniformly and uses the cosine at that site.

In the all-rows subset the unnormalized absolute spectral mass before angular conditioning is at least \(2^{-t}(T-1)^t\). Each pair of private prime factors supplies \((p-1)(q-1)/\sqrt{pq}\ge T-1\) for integer primes \(p,q>T\); the remaining component of each row has transform of absolute sum at least one by inversion at a unit. By equation (1), each sign has \(\delta(1+O(T^{-1/8+o(1)}))/2\) of this subset's mass in the central band. The unnormalized sums of the positive and of the absolute negative **real window terms** in that band are consequently each at least
\[
                    c\delta W_o\,2^{-t}(T-1)^t .
\]
Separate relative approximations to the two totals would need errors on the inverse of this scale to guarantee unit absolute accuracy after subtraction using only their error bars. Exact generation of a normalized frequency of either sign does not evaluate this difference. The estimate leaves open an arithmetic computation that couples or sums their contributions.

## Exact finite checks

The supplied program compares the two-prime procedure with enumeration of all frequencies, using integer CRT and rational endpoints. On the one-row panel \((33,29,53)\), the positive and negative counts were 69 and 60 in \([0,1/224)\), and 158 and 144 in the arc of width \(1/96\) starting at \(127/128\). In the first negative case, the uncorrected normalized point probabilities ranged from \(3/184\) to \(7/368\), while the corrected law gave \(1/60\) at each site. Six further four-prime tests covered a parity constraint, two coupled constraints and a fully specified vector, on both an ordinary and a wrapped arc. All ten corrected supports and point probabilities agreed exactly. The programs test the sampling identity at fixed finite moduli; estimate (1) supplies the asymptotic acceptance guarantee.

The question of separating the two signs inside a global angular band arose in the collaborative Jacobi-panel research discussion.
