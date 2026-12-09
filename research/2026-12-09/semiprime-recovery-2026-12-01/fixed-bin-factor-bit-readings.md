# Reading the low bits of a factor in two fixed bins per level

Let \(N=pq\) for distinct odd primes. A public unit \(d\) of Jacobi sign \(-1\) names \(p\) by \((d/p)=1\). The other local sign is negative. The [adaptive transcript sampler](adaptive-shared-phase-binary-transcripts.md) handles a short sequence of binary readings of a shared frequency. Here the aperture of the first reading is large. At an appropriate width its marginal bin, even at this aperture, is easy to generate. A particular last sign carries the information about \(p\).

## An exact arithmetic signal

Draw \(r\) uniformly from all of \(\mathbb Z/N\), and \(b\) a fair bit. The public value \(X=d^br^2\bmod N\) has probability
\[
                 \Pr(X=x)=\frac{1+\chi_p(x)}N
\]
at **every** residue. At \(p\) either value of the bit gives the same square distribution, with multiplicity \(1+\chi_p(x)\). At \(q\) the two square classes average to the uniform law, including zero. Independence of the CRT coordinates conditional on \(b\) gives the identity. Equivalently this is the dilation projection of the [two-character square-count identity](paired-conic-measurements-and-factor-frequencies.md), using the [subgroup naming convention](a-labelled-sample-for-one-mixed-root.md). Subtracting a uniform sample measures the signed spatial signal \(\chi_p\) exactly in expectation against any bounded public weight. It does not evaluate that character at chosen positions. The squared additive Fourier coefficients of the signal select \(j/p\) uniformly over \(1\le j<p\). Drawing \(X\) in the spatial domain and drawing this nonzero harmonic are distinct operations.

## What one terminal sign measures

Set \(D_U(\theta)=U^{-1}\sum_{a=0}^{U-1}e(a\theta)\) with \(e(x)=\exp(2\pi ix)\). At a fixed harmonic \(\theta=j/p\), the first label \(h\in\{0,\ldots,U-1\}\) has probability \(|D_U(2\theta-h/U)|^2\). The last sign \(B\in\{\pm1\}\) has conditional mean \(\cos(2\pi(\theta-h/(2U)))\) at that **same** harmonic. This is one length-\(2U\) Fourier bin written as its coarse label \(h\) and the choice of \(h\) or \(h+U\). Indeed the likelihood of either outcome equals \(|D_{2U}(\theta-y/(2U))|^2\) for the corresponding \(y\). This is also the start-averaged power law of the arithmetic signal on a uniform translate of a length-\(2U\) strip, with starts weighted by strip energy. Summing unnormalized power over uniform starts removes cross terms between distinct harmonics. Normalizing each strip before averaging instead changes positive event weights by a factor \(1+O(1/U)\) for \(p/2<U<p\): the strip contains at most two zeros of the character and has squared norm between \(2U-2\) and \(2U\).

First include \(j=0\). For \(U<p\) the coarse marginal is uniform since distinct \(2a,\ 0\le a<U\), are distinct modulo \(p\). With \(j=0\) removed, the conditional distribution of the admitted coarse label \(h\ne0\) is still **exactly uniform among those \(U-1\) labels**: the zero harmonic always gives \(h=0\). Its unconditional mass at each nonzero bin is \(p/[(p-1)U]\). Thus the admitted marginal is publicly samplable in expected polynomial bit work, even at width comparable with the hidden prime. This does not sample its terminal sign.

For \(p/2<U<p\) and \(0<h<U\), the terminal sign satisfies
\[
 \mathbb E[B\mid h]=(2-p/U)\cos\!\left(2\pi p h/(2U)\right). \tag{1}
\]
For the padded harmonic its unconditional fine bin law is \([1+(2-p/U)\cos(2\pi p y/(2U))]/(2U)\). In the squared geometric sum of length \(2U\), only ordinary differences \(0,\pm p\) survive averaging over the harmonic. Their multiplicities are \(2U,\,2U-p,\,2U-p\). The two choices \(y=h,h+U\) have opposite cosines since \(p\) is odd. Removing \(j=0\) deletes no outcome for the indicated \(h\). This proves (1) with the original nonzero harmonic prior. The contrast \(2-p/U\) is order one at the widths used below. Positive normalized bin probabilities are always for one sign **conditional on the specified bin**.

## A fixed list that distinguishes the factor

Try widths of the forms \(3\cdot2^k\) and \(4\cdot2^k\) up to \(N\). Their sorted successive ratios are at most \(3/2\). For large \(p\), taking the first width at least \(3p/5\) gives \(3p/5\le U< p\), in fact \(U\le9p/10\). Write \(v=v_2(2U)\) and \(A=2-p/U\ge1/3\). Use \(P\in\{p,-p\}\) with \(P\equiv1\bmod4\). For \(j=3,\ldots,v\) preselect
\[
              h_j=2U/2^j,\qquad h'_j=h_j+U/2 .
\]
Both are integers strictly between zero and \(U\). Their means in (1) are \(A\cos(2\pi P/2^j)\) and \(-A\sin(2\pi P/2^j)\). For the second identity use \(P\equiv1\bmod4\) and \(h'_j-h_j=U/2\). The two lifts of the residue of \(P\bmod 2^{j-1}\) to modulus \(2^j\) give opposite vectors. Use the sign of the coordinate with larger predicted absolute value. Its true magnitude is at least \(1/(3\sqrt2)\). Simultaneous additive errors below \(1/8\) therefore suffice to recover every bit. With approximate independent binary draws, bias at most \(1/16\) and \(O(\log(\log N/\eta))\) draws per sign give that guarantee with failure probability at most \(\eta\), by Hoeffding and a union bound. No tags depend on observed answers.

Finally \(2^v\ge2U/3\). Test both residue classes \(\pm P\bmod 2^v\) against the positive integers in \((U,2U)\); this gives at most four candidate integers. Their gcds with \(N\) recover a proper divisor. The book-keeping and number of distinct widths and bins are polynomial in \(\log N\). A width giving no guarantee may return arbitrary signs, and must still respect the time budget; checked divisors are the only accepted outputs. Fixed small primes can be tried directly. This covers unequal as well as comparable prime factors.

Fewer bins suffice if one uses the monic linear small-root theorem for divisors [as in the translated bank](translate-bank-incidence-and-search.md). Put \(n=\lceil\log_2N\rceil\) and round \(\log_N U\) down to a multiple \(\beta\) of \(1/n\), so \(p\ge N^\beta\) at the good width. For a signed candidate residue \(r\) modulo \(M=2^j\), the true candidate satisfies \(p=r+Mx\), \(0\le x\le2U/M\). Thus \(x\) is a root of \(X+rM^{-1}\) modulo \(p\). Stop if \(2U/M\le N^{\beta^2}/4\) or on reaching \(j=v\), whichever comes first. The monic theorem lists and verifies the relevant small roots for bounded-below \(\beta\), in particular on balanced inputs. This needs at most \(\tfrac14\log_2 N+O(1)\) bit levels on balanced inputs, since \(\log_2U-(\log_2U)^2/\log_2N\le\tfrac14\log_2 N\). The final direct enumeration proof above does not require a small-root assumption or a prime-size restriction.

## Two translated bin readings suffice at a random address

The two addresses can also have a common random offset. Fix \(0<k<U\), set \(\alpha=\pi p/U\), and draw \(H\) uniformly from \(S=\{0,\ldots,U-1\}\setminus\{0,U-k\}\). Let \(H'=(H+k)\bmod U\) and \(w=\lfloor(H+k)/U\rfloor\). Suppose the two terminal signs are independent draws conditional on these addresses, each with the law in (1). Then
\[
 \mathbb E[(-1)^w B_H B_{H'}]
 = A^2\,\frac{U-4}{2(U-2)}\cos(\alpha k).
 \tag{2}
\]
Indeed, the sign on wrap converts the second cosine to \(\cos(\alpha(H+k))\) because \(p\) is odd. Summing \(\cos(\alpha H)\cos(\alpha(H+k))\) over all \(U\) addresses gives \(U\cos(\alpha k)/2\), as the double harmonic sums to zero. Each removed address contributes \(\cos(\alpha k)\). This proves the exact correction for the nonzero-harmonic law. Using gaps \(k=h_j,h'_j\) now recovers the two bit quadratures with the same sign test. For \(U\ge8\) on a good width the larger coordinate has magnitude at least \(1/(27\sqrt 2)\). An estimate of the signed product mean to error \(1/64\) suffices. A source that directly produces that mean to sufficient accuracy can replace the two independent conditional signs. Merely sharing an anchor does not ensure (2) when the two signs have unknown conditional covariance.

There is a concrete cost comparison if **independent unconditional fine-bin draws are supplied**. Discard labels outside \(S\) in a first table. In an independent second table subtract \(k\bmod U\) from each coarse label and discard keys outside \(S\). At a good width the retained keys in each table are uniform on \(S\), with acceptance probability bounded below by a constant. Use \(m=\lceil\sqrt{|S|}\rceil\) entries per table. The \(m^2\) cross-table equality indicators are pairwise independent, each with probability \(1/|S|\). The second moment bound gives probability at least \(1/2\) of a match. Sorting finds one in \(O(m\log m)\) comparisons. Break ties by the original draw indices so symmetry under permutations of \(S\) makes the matched address uniform. Selection uses only coarse labels, preserving independence of the two signs conditional on their addresses. A failed batch can be restarted. Conversely, two independent tables of size \(m\) have probability at most \(m^2/|S|\) of any such match. For this way of obtaining (2), the first bit costs order \(\sqrt U\) supplied draws. This is order \(N^{1/4}\) on balanced inputs.

If the signed residue \(P\bmod M\) for \(M=2^j\mid 2U,\ j\ge2\), is already known, larger classes of labels can be used. Write \(D=2U/M\), \(H=R+Dt\), \(0\le R<D\). For \(R\ne0\), conditioning on \(R\) in the admitted marginal makes \(t\) uniform on \(\{0,\ldots,M/2-1\}\). Equation (1) gives the exact complex mean
\[
 \mathbb E[2 B_H e(-(P\bmod M)t/M)\mid R]
   = A e(PR/(2U)).
\]
The conjugate harmonic sums to zero since \(P\) is odd. For even \(D\ge 6\), match two independent such records a distance \(D/2\) apart modulo \(D\), excluding both zero residues. Multiply the conjugate of the first weighted sign by the second. Correct a wrap by \(e(P/M)\), which is known. The product has mean \(A^2 e(P/(2M))\), so the next two lifts give opposite phases. The required match takes order \(\sqrt D\) supplied draws, and the bounded weights allow constant-accuracy estimation. For the schedules here an odd \(D\) at the last level is \(1\) or \(3\), and when \(D\le 4\) the remaining integer candidates can be enumerated. The first pairing still starts at \(M=4\).

## Acquisition and cost

### Using the four near-flat cyclic masks

Let \(c_i\) be the four real sign words at cyclic width \(N\), let \(A_i(k)=\sum_x c_i(x)e(-kx/N)\), and put \(S(k)=\sum_i|A_i(k)|^2\). Use the [near-flat power bound](paired-frequency-readings-and-cyclic-masks.md) \(|S(k)/(4N)-1|\le\epsilon_N=o(1)\). To see where a labeled comparison enters, form the two linear filters
\[
 m_{i,\pm}(x)=\big(c_i(x)\ \pm\ e(\phi)c_i(x-d)\big)/2 .
\]
Their powers at \(k\) are \(|A_i(k)|^2[1\pm\cos(2\pi(dk/N-\phi))]/2\). Thus the signed branch of a coherent comparison of two translates gives the binary quadrature at that harmonic whenever the channel has positive power there. With \(\phi=0\) the filters are real. A general phase uses a linear combination with complex coefficients. This is a spectral identity. Obtaining the power-weighted outcomes from the public integer \(N\) still requires an arithmetic implementation.

In particular, apply the four original filters to the arithmetic signal before the strip measurement, summing unnormalized powers over channels and over strip starts while **retaining \(h,B\)**. The only change in (1) before conditioning is that the latent harmonic \(k=jN/p\) receives the multiplier \(w(j)=S(k)/(4N)\). For a chosen nonzero bin, write \(E_h\) for expectation in its original conditional law. The new mean is \(E_h[wB]/E_h[w]\). Since \(|B|\le1\), its difference from \(E_h[B]\) is at most \(2\epsilon_N/(1-\epsilon_N)\), independently of the probability of reaching \(h\). The same argument for successive fixed banks uses the ratio of their maximum and minimum accumulated weight. For \(u\epsilon_N=o(1)\) the distortion of each conditional mean is \(o(1)\), even at the resolving width. With two conditionally independent signs at prescribed translated addresses, the change in their product mean is at most the sum of their respective mean errors. This preserves the bit test for the actual near-flat bound at all sufficiently large \(N\).

There is also a limitation specific to keeping only the four channel names. Given an unknown \(j\) uniform on \(1,\ldots,p-1\), suppose each read returns an independent channel name with probabilities \(|A_i(jN/p)|^2/S(jN/p)\). After \(t\) reads the four counts are sufficient for \(j\). For any decoder the chance of guessing the exact \(j\) is at most \(\min(1,\binom{t+3}{3}/(p-1))\): sum the maximum class-conditional probability over count vectors and divide by \(p-1\). Ordinary translations of an individual channel have the same powers. On balanced inputs at \(t=L_N[1/4,O(1)]\) this exact-frequency recovery probability is \(N^{-1/2+o(1)}\) or smaller. The estimate concerns reconstruction of the latent frequency in this specified experiment. It leaves other ways of learning a divisor open.

### Operations supplied by the arithmetic source

The unrestricted-square spatial samples, sampling the admitted coarse label, constructing all the bin addresses, and converting the conditional signs into a verified divisor each have polynomial cost. The missing operation is the **independently reset terminal sign in one of these specified bins**, or a factor exit, with constant mean accuracy. An implementation with \(L_N[1/4,O(1)]\) expected work on every attempted width and the stated accuracy on a good width would yield the requested all-input bound. An additive absolute estimate of an unnormalized bin power does not supply this operation. Even if unconditional fine bins were supplied, waiting for a preselected coarse bin requires \((p-1)U/p\) draws on average on the good width. The short-transcript compiler is a separate, acquired algorithm: at the resolving width the Fourier support of the window already extends past the hidden prime.

Equation (2) gives a second sufficient operation, estimating the translated sign product at a specified **gap** with a random anchor. The independent-table method prices this operation given unconditional fine-bin draws. Neither that fine-bin source nor a quarter-cost matched source follows from the public spatial samples.

Conversely, from the factorization one can identify the named \(p\) by Euler's criterion and evaluate (1) or (2) to the required constant precision in polynomial bit work at every good width. Thus a black box promising those mean estimates on good widths and bounded running time elsewhere is equivalent to factoring up to polynomial and confidence-amplification costs. Its mathematical value here is that it specifies which measured statistic would suffice. Computing it from the public spatial source is the part that could improve the factoring algorithm.

## Numerical checks

Exact histograms on 42 ordered small semiprimes verified the spatial source, including at zero and nonunits. Direct strip transforms on these inputs verified 582 conditional means and all 42 divisor decodes. The residue decoder also passed 1,272 prime-width tests with additive perturbations of magnitude up to \(0.124\). Separately, direct transforms on all 90 eligible prime/even-width pairs with \(11\le p<55\) and \(U\ge8\) verified 2,374 translated products and 1,469 folded means. The largest absolute discrepancy for the translated products was below \(9\cdot10^{-15}\). These tests used known factors to generate the reference measurements.

A separate check on four generated sign channels at each of five small composite widths compared 6,880 signed filter powers against their phase formulas and all 36 eligible conditional means against the bound for their measured spectral weight range. These small masks tested the identities, without using the asymptotic construction.
