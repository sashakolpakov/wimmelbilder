# CRT-compatible gcd readouts of centered-norm tests

Fix an odd integer \(n>1\), set \(M=n^2\), and prescribe any low digit \(0\le u<n\). Write \(e_m(x)=\exp(2\pi i x/m)\). The centered conic norm has the law of \([U^2]_M\), where the mass at \(U=a\) is proportional to \(\big|\sum_{z^2=1\bmod M}e_M(az)\big|^2\). Conditional on \([U]_n=u\), write \(U=u+nj\) with \(j\bmod n\). A uniform replacement for \(j\) gives at least **half** the true probability of obtaining a proper factor from any one CRT-compatible gcd readout. A depth-\(d\) binary test tree selecting the readout introduces an additional factor of at most \(2^d\) in the success comparison. The replacement uses unfactored input. The prime-pair witness was proposed by ROOT. The independent retention argument and its factor-of-two refinement complete the joint derivation. [Centered norm identity](centered-dual-norms-and-projections-of-conic-fourier-intensity.md)

## A uniform replacement

For the proof only, write \(n=\prod_i b_i\) with \(b_i=p_i^{a_i}\). The conditional coordinates \(j_i=j\bmod b_i\) are independent. Their densities relative to the uniform distributions \(\mu_i\) are
\[
 \rho_i(j_i)=1+\cos\!\left(\frac{4\pi}{b_i^2}
             \left[(M/b_i^2)^{-1}(u+nj_i)\right]_{b_i^2}\right).
\]
Indeed each of the two root phases at \(b_i^2\) contributes one term to its local Fourier sum. Taking the squared magnitude and normalizing gives the displayed density. Adding \(b_i\) to \(j_i\) does not change its argument modulo the period, and averaging the cosine over \(j_i\bmod b_i\) gives zero since \(n/b_i\) is a unit there and \(b_i\) is odd. CRT factors the joint weight. Thus \(0\le\rho_i\le2\) for every \(u\), including \(u=0\) and nonunits. [Conditional prime-power coordinates](exact-joint-measurements-of-the-centered-norm-high-digit.md)

Call a function \(t:\mathbb Z/n\to\mathbb Z/n\) CRT-compatible if, for every \(b_i\), the residue \(t(j)\bmod b_i\) depends only on \(j\bmod b_i\). Let \(J\) have the true conditional law and let \(W\) be uniform modulo \(n\). Then
\[
 \Pr\{1<\gcd(t(J),n)<n\}\ \le\
                  2\,\Pr\{1<\gcd(t(W),n)<n\}.                         \tag{1}
\]
To couple the inputs, draw the independent true coordinates \(J_i\). Independently at each coordinate, keep \(J_i\) with probability \(1/2\). Otherwise draw a replacement with density \(2-\rho_i\) relative to \(\mu_i\), independently of everything drawn so far. Each resulting \(W_i\) has law \(\mu_i\), and the \(W_i\) are independent. This coupling is used to prove (1). The implemented procedure draws \(W\) directly as a uniform integer modulo \(n\).

Fix a successful \(J\). There are at most two coordinates needed to witness success, with \(p_i\mid t(J)\) and \(b_k\nmid t(J)\), allowing \(i=k\). Keeping both coordinates would already give a bound of four in (1). For the sharper bound, first suppose \(0<v_{p_i}(\gcd(t(J),n))<a_i\) for some \(i\). Keeping that one coordinate preserves a proper gcd with probability at least \(1/2\). This includes the single-prime witness \(i=k\) at a repeated prime power.

In the remaining case every coordinate has divisibility either zero or full. Some \(i\) is full, meaning \(b_i\mid t(J)\), and some distinct \(k\) is absent, meaning \(p_k\nmid t(J)\). Conditional on this fixed \(J\), the full flags of \(t(W)\) at \(i,k\) are independent by CRT compatibility and independent replacements. Their probabilities \(A,B\) satisfy \(A\ge1/2\) and \(B\le1/2\). The flags differ with probability \(1/2-2(A-1/2)(B-1/2)\ge1/2\). Whenever they differ, a whole prime power divides \(t(W)\) and another fails to divide it, so the gcd is proper. Averaging over \(J\) proves (1).

The constant two is sharp even for the native law at \(u=1\) and a linear readout. Take \(n=pq\) squarefree with distinct odd primes and let \(j_0\bmod p\) maximize the local density. The \(p\) phase angles are equally spaced, so \(\rho_p(j_0)\ge1+\cos(\pi/p)\). For \(t(j)=q(j-j_0)+p\), the gcd is proper precisely when \(j=j_0\bmod p\), since \(q\) never divides \(t(j)\). The ratio of the two probabilities in (1) is exactly \(\rho_p(j_0)\), tending to two as \(p\) grows. This sharpness example uses the primes in the supplied coefficients.

## A readout selected by hard tests

Suppose a program runs at most \(d\) binary tests on the same latent digit and then attempts to split \(n\) using \(\gcd(t_\sigma(j),n)\), where \(\sigma\) is the reply path. Allow auxiliary randomness independent of \(j\) conditional on the supplied low. Once that randomness is fixed, assume that the circuit at each forced path can be constructed and evaluated within the charged cost and that \(t_\sigma\) is CRT-compatible. The tests themselves may use the canonical high digit \(y=[\lfloor u^2/n\rfloor+2uj]_n\) and arbitrary earlier replies. Pad early leaves to depth \(d\) by repeating their readouts. [Hard tests at prescribed lows](public-phase-correction-for-prescribed-centered-norm-tests.md)

Sample the program randomness, a uniform \(d\)-bit string \(\sigma\), and one independent uniform \(W\bmod n\). Force that path, evaluate \(t_\sigma(W)\), and return its gcd with \(n\) whenever proper. Let \(\eta\) be the verified success probability of the true program at this low. Conditional on the program randomness, summing over its true paths and dropping each path-reach condition gives
\[
 \eta_{\rm seed}\le\sum_{\sigma}\Pr_J\{1<\gcd(t_\sigma(J),n)<n\}
 \le 2\sum_{\sigma}\Pr_W\{1<\gcd(t_\sigma(W),n)<n\}.
\]
Consequently the implemented procedure succeeds with probability at least \(\eta/2^{d+1}\). Each attempt costs one forced path, a uniform residue draw and one gcd, with polynomial overhead in the input length and \(d\). Independent repetitions cost at most \(2^{d+1}/\eta\) attempts in expectation when \(\eta>0\). The bound is conditional at each prescribed low, so it also averages over any available prior on that low. It compares verified successes and requires no simulation of the transcript distribution.

Ring circuits modulo \(n\) with supplied coefficients qualify. They may use the affine high digit \(y\) as a ring input. For a supplied nonnegative binary exponent \(E\), powering a ring value costs \(O(\log(2+E))\) modular multiplications and preserves CRT compatibility, also when the exponent is chosen by the frozen path or seed. A variable exponent formed from a canonical representative can violate the hypothesis. For instance at any odd \(p\mid n\) with \(p<n\), \(j=0\) and \(j=p\) agree modulo \(p\), and \(2^{[j]_n}-1\) takes different values modulo \(p\) by Fermat's theorem. For squarefree \(n\) this gives a failure of compatibility on a whole prime-power coordinate. The running time includes evaluating the readout and obtaining its prescribed input data.
