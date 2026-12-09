# Two labeled Fourier powers for a bit of a prime factor

Let \(N=pq\) with distinct odd primes. Choose a public unit \(d\) with Jacobi symbol \(-1\), and name the prime \(\ell\mid N\) at which \(d\) is a quadratic residue. The signed spatial source for \(\chi_\ell\) has equal Fourier power at the nonzero harmonics \(k/\ell\), \(1\le k<\ell\). For example, with \(b\) a fair bit and \(u\) uniform modulo \(N\), \(d^bu^2\) has probability \((1+\chi_\ell(x))/N\) at \(x\). Subtracting a uniform spatial draw gives the signed source. The two labeled powers below have an exact constant gap at every bit depth. This defines the target distribution without requiring a rare coarse bin. Generating its branch sign from the spatial source is a separate cost. [Spatial source and previous rectangular-bin calculation](fixed-bin-factor-bit-readings.md)

## An exact constant at every dyadic lift

Write \(\sigma(x)=(-1)^{(x-1)/2}\) for odd \(x\), and \(P=\sigma(\ell)\ell\), so \(P\equiv1\bmod4\). Suppose \(r\) is the known residue of \(P\bmod H\), where \(H\ge4\) is a power of two. Set \(m=2H\). Take an integer \(D\) with \(m\mid D\) and
\[
                         5D\le\ell\le12D.
\]
The public sign word \(w_m\) is \(+1\) on the first half of each period \(m\) and \(-1\) on the second half. Use two disjoint windows with weights
\[
\begin{aligned}
 A(a)&=w_m(a) &&(0\le a<D,\ a\equiv0\bmod4),\\
 B(b)&=w_m(b-\sigma(b)r) &&(5D\le b<13D,\ b\text{ odd}).
\end{aligned}
\]
Weights elsewhere are zero. These masks have \(D/4\) and \(4D\) occupied addresses at every depth. An individual weight takes polynomial bit work to compute from its index. Let \(\widehat A(k)=\sum_a A(a)\exp(2\pi iak/\ell)\), with the same convention for \(B\). Define
\[
 S_\pm=\sum_{k=1}^{\ell-1}|\widehat A(k)\pm\widehat B(k)|^2,\qquad
 \Pr(Z=\pm1)=\frac{S_\pm}{S_++S_-}.
\]
Here powers are summed over harmonics before normalizing the two outcomes.

The exact mean and probabilities are
\[
 \mathbb EZ=\frac{2}{17}(-1)^{(P-r)/H},\qquad
 \Pr(Z=+1)\in\left\{\frac{19}{34},\frac{15}{34}\right\}.
\]
To prove this, both masks have zero DC. Translation by \(H\) within a complete \(m\)-block pairs opposite weights with the same address class modulo 4. We may therefore include \(k=0\) in all energy sums. Fourier orthogonality retains exactly the pairs of addresses that agree modulo \(\ell\). Within either mask all differences are even and shorter than \(2\ell\). This makes their self energies, divided by \(\ell\), equal to \(D/4\) and \(4D\). Across the masks the difference \(b-a\) is positive, odd, and less than \(3\ell\). Its only possible multiple of \(\ell\) is \(\ell\) itself. Every occupied \(a\) pairs with \(b=a+\ell\) in the second window. At that address \(\sigma(b)=\sigma(\ell)\), so
\[
 A(a)B(a+\ell)=(-1)^{(\ell-\sigma(\ell)r)/H}
               =(-1)^{(P-r)/H}.
\]
Twice this cross sum divided by the sum of the self energies gives the claimed mean. In particular, the sign has the same magnitude whichever prime was named.

## Choosing the width and paying for the reading

For the balanced case \(p<q<2p\), put \(S=\sqrt N\). Let \(E\) be the largest power of two at most \(S/256\) and let \(D=E\lceil S/(8E)\rceil\). For sufficiently large \(N\),
\[
 S/8\le D<33S/256,\qquad
 5D<S/\sqrt2<p<q<\sqrt2S<12D .
\]
Ceilings can be computed by integer square comparisons. The same \(D\) now works publicly for both primes and every modulus \(m\) through \(E\). Starting from \(P=1\bmod4\), the more probable branch gives each successive lift. At the end, testing the integers in the balanced interval congruent to either \(P\) or \(-P\bmod E\) takes only constantly many gcds because \(E>S/512\). More generally, for every sufficiently large \(\ell\), one power of two \(D\) has \(5D\le\ell<10D\). Trying the \(O(\log N)\) powers of two, stopping at \(m=D\), and checking all candidates in \([5D,12D]\) removes the balance promise. A sampler used this way needs a time bound on every trial width, including incorrect ones. Correct gcd outputs suffice across all trials. Small primes can be tried directly.

Independent signs with mean error at most \(1/20\), conditional on the current correct prefix, suffice. Repeating each reading \(O(\log((\log N)/\eta))\) times bounds the chance of any wrong lift at the good width by \(\eta\). Thus a classical sampler taking \(L_N[1/4,O(1)]\) work per reading under those conditions would give the factoring bound. Describing a mask and drawing its normalized branch are different operations.

One direct attempt prices the distinction exactly. Draw a uniform occupied address from each window and compute \(\gcd(b-a,N)\). On the balanced width there are \(D^2\) pairs. For each of the two primes exactly \(D/4\) pairs give that factor, and the two sets are disjoint. Hence a proper factor occurs with probability \(1/(2D)\) per independent pair. This method costs \(\Theta(\sqrt N)\) trials on balanced inputs. The count applies only to this sampling policy.

## Which signs can already be sampled from the public integer?

At \(H=4,r=1\), the lift sign is the Legendre symbol \((2/\ell)\). For \(N=3,5\bmod8\) we can take \(d=2\), naming exactly the prime with \((2/\ell)=+1\). Its signed representative is \(1\bmod8\). A public coin with positive probability \(19/34\) therefore samples this specific labeled branch exactly. This uses the freedom to name the factor and leaves its size order unknown. For \(N=1,7\bmod8\) both local signs agree. Sampling the first sign to constant bias then distinguishes the two possibilities for the fixed-base predicate \(2\in QR_N\).

There is a verifiable higher-bit extension on some inputs. Put \(h_0(x)=x\), \(h_{j+1}(x)=h_j(x)^2-2\). Suppose a public \(x\) satisfies \(h_{k-2}(x)=0\bmod N\), \(k\ge2\). Over either odd prime field, the roots of this equation are \(x=w+w^{-1}\) for primitive \(2^k\)-th roots of unity \(w\). Frobenius fixes the trace exactly when \(\ell=\pm1\bmod 2^k\), giving \(2^{k-2}\) roots in that case and zero otherwise. If \(v^2=w\), then \((v+v^{-1})^2=2+x\). This trace is fixed exactly when \(\ell=\pm1\bmod2^{k+1}\). Consequently \(2+x\) is a unit and its local Legendre symbol tests exactly that next congruence, independently of which witness was used.

On a mixed next bit, the Jacobi symbol of \(2+x\) is \(-1\). Choosing this as the naming unit makes \(P=1\bmod2^{k+1}\) on the named side, and yields the \(19/34\) coin at that lift. The failure of the higher congruence at the other prime also ends this simultaneous trace construction. One paid search at \(k=3\) tests \(uN+2\) for an integer square for each \(u\) in a public list. Each test is polynomial in its input bit length. For a balanced example, \(6887=71\cdot97\) and \(6887+2=83^2\). The public unit \(85=2+83\) names the prime \(97=1\bmod16\). The other prime has signed representative \(-71=9\bmod16\). The square test and the naming unit use only \(6887\). A short list has no proved coverage of general balanced inputs. Higher rational power-residue symbols can encode local data too. Hittmeir gives reductions *to* computation of those symbols. [Hittmeir, Theorems 1.4–1.5](https://arxiv.org/pdf/1604.07791#page=3)

Fixed quadratic naming tables also have a precise limitation. Fix any finite list of nonzero integer bases and a fixed public product modulus \(M\). To flip the lift of \(P\bmod 2^j\) to \(2^{j+1}\), \(j\ge3\), preserve the prime residues at all relevant odd moduli and modulo 8. At the required dyadic precision multiply the first prime residue by \(1+2^j\) and the second by its inverse. The product residue is unchanged, as are all local Legendre symbols in the fixed list by quadratic reciprocity. The first signed prime's lift flips. The Chinese remainder theorem and the prime number theorem for fixed progressions realize both sets of residues by distinct primes in a common interval \([X,2X)\) for all sufficiently large \(X\). Thus even a supplied fixed table and \(N\bmod M\) leave ambiguous next bits. This statement allows different input integers in the two examples. It does not bound algorithms using the full \(N\) or input-dependent measurements.

Exact finite checks verified 2,474 folded-energy ratios and 768 prime/depth trace tables. Direct complex sums over nonzero harmonics independently checked 12 of the smallest mask cases, with maximum error below \(1.5\cdot10^{-15}\). The checks used known primes as reference values. The missing step remains an arithmetic source for the higher labeled signs on the remaining inputs.
