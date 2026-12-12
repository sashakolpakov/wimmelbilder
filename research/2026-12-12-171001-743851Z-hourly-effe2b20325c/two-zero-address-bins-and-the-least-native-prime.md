# Two zero-address bins and the least native prime

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge25\) be composite and coprime to six. Write \(p\) for its least prime and \(\Omega(n)\) for its number of prime factors counted with multiplicity. Set \(B=512\lceil\sqrt n\rceil\) and supply a prime pad \(C>\max(n,2B)\). Consider two independent observations, each generated at the prescribed first residue \(r=0\) in the common-rank experiment on \(nC,3nC\). Each reports the integer bin \(b=\lfloor Bv/C\rfloor\) of the hidden address. The decoder needs only \(n,B,b_1,b_2\). If \(p\le n^{1/3}\), it returns a verified proper divisor with probability greater than \(0.95\) after constant trial division. Its work beyond the two supplied observations is polynomial in the input bit length. In particular this includes every input with \(\Omega(n)\ge3\), also when prime factors repeat. The same pad may be used on both independent draws. [Physical address law and the priced coarse-partition sampler](https://github.com/sashakolpakov/wimmelbilder/blob/cb02e7807fdff80fd52364efd52998173b77bb43/research/2026-12-12-165035-739618Z-hourly-b8230773552c/address-bins-and-common-rank-row-reports-on-a-random-prime-pad.md).

## The denominator visible at zero residue

Put \(s=(p-1)/2\), and let \(W=I-J\) for independent uniforms on \(0\le I<s-1\) and \(0\le J<s\). The conditional address is \(v=[-2p^{-1}W]_C\), using least nonnegative residues. If \(j=[2W C^{-1}]_p\), then
\[
            \frac vC\equiv\frac jp-\frac{2W}{pC}\pmod1 .
\]
The circular error is strictly below \(1/C\). There are \(p-3\) consecutive possible values of \(W\). Multiplication by \(2C^{-1}\) modulo \(p\) preserves their distinctness, and no value of \(j\) has mass above \(1/s\). The numerators in the two measurements are independent. Thus a bin midpoint \(y=(2b+1)/(2B)\) is within \(1/B\) of \(j/p\) on the circle. Different integer lifts of \(j\) have the same effect on the lattice.

## Two measurements

First test divisors through \(1024\), stopping on the first hit. Otherwise use ordinary \(3/4\)-LLL on the rank-three integer lattice
\[
       \bigl(u,\ (2b_1+1)u-2Bz_1,\ (2b_2+1)u-2Bz_2\bigr),
       \qquad u,z_1,z_2\in\mathbb Z .
\]
Choosing \(u=p\) and the two appropriate integer lifts gives a vector of norm at most \(3p\). The first LLL vector has norm at most \(6p\). Its first coordinate is nonzero because a nonzero vertical vector has length at least \(2B\). Also \(|u|\le6p<n\). Test \(\gcd(u,n)\) and return it if proper. This is the common-denominator lattice used earlier for noisy multiples and short-window harmonics. Here both near-grid estimates hold on every conditional draw. [Prior lattice and maximum-atom argument](https://github.com/sashakolpakov/wimmelbilder/blob/cb02e7807fdff80fd52364efd52998173b77bb43/research/2026-12-09-081504-600657Z-hourly-8c92c8a5c609/passive-carry-counts-and-simultaneous-noisy-multiples.md).

For either coordinate, the residual bound for this vector implies
\[
                 \left\|u j_i/p\right\|_{\mathbb R/\mathbb Z}
                 \le 6p/(2B)+6p/B=9p/B.
\]
For a fixed nonzero residue \(u\bmod p\) at most \(1+18p^2/B\) possible residues \(j_i\) meet this condition. Their combined probability is at most \(3/p+54p/B\), since \(1/s\le3/p\). Union over at most \(p-1\) nonzero residues after taking the product of the two independent probabilities. The chance that any wrong residue can qualify is at most
\[
                    \left(3/\sqrt p+54p^{3/2}/B\right)^2 .
\]
For \(p>1024\) and \(B\ge512p^{3/2}\) this is below \(0.05\). On the complementary event \(p\mid u\), so the computed gcd is proper. Independent batches can be tried until verification. The same calculation works for any \(B\ge512p^{3/2}\) with \(C\ge2B\). For \(p\le n^{1/4}\), one measurement already suffices with constant probability: its nonzero numerator gives a reduced fraction \(j/p\) within \(1/B<1/(2p^2)\) of the midpoint. Test the denominators of the continued-fraction convergents, allowing a neighboring integer lift at the seam.

## Precision for general inputs and the acquisition cost

For completeness the same lattice with \(k=\lceil\sqrt L\rceil\), \(L=\lceil\log_2(2n)\rceil\), and \(B=\lceil 2^{4k}\sqrt n\rceil\), \(C>\max(n,2B)\), gives a polynomial-work receiver on arbitrary inputs. On inputs under the preceding cube-root threshold the first two samples suffice for all sufficiently large \(n\). Otherwise \(p>n^{1/3}\). The first-vector bound becomes \(R p\) with \(R=2^{k/2}\sqrt{1+4k}\). The probability of a wrong residue is at most \(p(3/p+9Rp/B)^k=o(1)\), by the same atom and midpoint bounds, and \(0<|u|\le Rp<n\) for all sufficiently large inputs. A fixed initial range can be handled directly. The earlier short-window frequency proof gives the corresponding precision tradeoff for a different measurement law. [Short-window frequencies and common denominators](https://github.com/sashakolpakov/wimmelbilder/blob/36870eab39d738d7896ddc854b207df0f7d289d4/research/2026-12-09/semiprime-recovery-2026-12-01/short-window-frequencies-and-common-denominators.md).

Each zero-address bin law is supported on at most \(p-3\) of the \(B\) bins. Its total variation distance from uniform is therefore at least \(1-(p-3)/B\). In the archived random-pad sampler an uncleared native factor leaves trial height \(H<p\); its public CDF tolerance \(128(1+\operatorname{bitlength}(n))/H\) exceeds \(1/B\) at these resolutions. Every uniform ticket lies within \(1/B+1/C<2/B\) of an internal regular boundary, even after rounding it to the native pad grid, so that particular certificate always reaches a repair. Neither a quarter-time supplier of these fine labels on balanced semiprimes nor a quarter-time decoder at \(B=\sqrt n\exp(O((\log n)^{1/4}(\log\log n)^{3/4}))\) follows from these bounds.

## Exact finite controls

A preregistered test supplied exact native bins for five three-factor inputs and applied the three-dimensional decoder using only the modulus, the bin count and the two labels. Among 640 pairs it found 639 proper divisors. The one miss occurred at \(101\cdot103\cdot107\); the finite decoder deliberately omitted the theorem's initial trial division. The last two fixtures were \(1009^2\cdot1013\) and \(1009^3\). These conditional measurements were generated using known factors for the controls. All five fixtures have least prime at most 1009. The finite code uses FLINT reduction parameters δ=0.75 and η=0.501. The experiment checked postprocessing only.
