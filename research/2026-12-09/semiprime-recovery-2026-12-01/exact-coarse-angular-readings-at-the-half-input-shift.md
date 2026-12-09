# Exact coarse angular readings at the half-input shift

Let \(N=pq\) with odd primes \(p\le q\), let \(H=\lfloor\sqrt N\rfloor\), and set \(I=\{2,\ldots,H\}\). Fix an integer \(B\ge H\), including \(B=16H\), and set \(d=(N-1)/2\). The shifted finite bank admits exact classical sampling of **\(k\bmod3\)** for \(3\nmid N\), and of **\(\gcd(2k+1,M)\)** for every public positive integer \(M\) coprime to \(N\). The expected bit work is polynomial in \(\log(2NBM)\).

The same proof works on the original shorter window \(I=\{h:N<2h^2,\ h^2<N\}\), \(H=\lceil\sqrt N\rceil\), for \(p<q<2p\). In both windows \(p\) is the unique row dividing \(N\), \(h\le H\) throughout, and \(I\) occupies a constant fraction of \([1,\max I]\). [All-ratio window and zero-phase sampler](an-angular-factor-label-for-all-factor-ratios.md) · [Balanced finite bank](coherent-multiple-bank-and-its-angular-marginal.md)

## The prime row

Write \(e(x)=\exp(2\pi i x)\), \(D_B(x)=B^{-1}\sum_{b=1}^B e(bx)\), and \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\) with value one at zero. The signal sums the following rows over \(h\in I\), with \(n=\lfloor hu\rfloor\):
\[
 \sqrt{h/(h-1)}\,e(hz)\,\mathbf1_{(n,h)=1}D_B(Nn/h)e(dn/h).
\]
Write \(Q_h(s)=B^{-1}\sum_{b=1}^B c_h(bN-s)\), where \(c_h(x)=\sum_{a\bmod h,\,(a,h)=1}e(ax/h)\). The cell integral gives residue \(r\bmod h\) unnormalized mass \(|Q_h(r-d)|^2/[h(h-1)]\). Conditional on \(r\), the integers \(k\equiv r\bmod h\) have probabilities \(\operatorname{sinc}^2(k/h)\), which sum to one.

The row \(h=p\) has mass one because \(Q_p(s)=c_p(s)\). The dominant residue \(d\bmod p\) has probability \(\alpha=1-1/p\). The complementary mass \(1/p\) is uniform over the other \(p-1\) residues, each followed by its sinc lift. Since \(2d=N-1\), the integers in the dominant residue are precisely \(k=(jp-1)/2\) with signed odd \(j\). Their conditional probabilities and a reference law are
\[
 w_p(j)=\frac{4\cos^2(\pi/(2p))}{\pi^2(j-1/p)^2},
 \qquad w_0(j)=\frac{4}{\pi^2j^2}.
\]
Both have total mass one. Draw \(w_0\) by a sinc lift with fractional part \(1/2\), taking \(j=2t+1\) when the sampled lift index is \(t\). The method applies to any public efficiently evaluable \(F\) for which the following two outputs have the same law under \(j\sim w_0\):
\[
                        F((jp-1)/2),\qquad F((j-1)/2).                 \tag{1}
\]
The second output can be generated without \(p\).

## An exact correction after a divisor probe

Intersect \(I\) with the shells \((2^{a-1},2^a]\), \(a\ge1\). From each nonempty shell of size \(K_a\), choose \(\min(4,K_a)\) distinct uniform integers without replacement and test divisibility into \(N\). Only \(p\) can pass. In its shell the hit probability is \(\beta=\min(1,4/K_a)\). Since \(K_a\le p\), either \(\beta=1\) or \(\beta\ge4/p\). If no probe passes, return the reference output in (1). We need the value of \(\beta\) only after a hit, when \(p\) and its shell are known.

Define \(R_j=\alpha w_p(j)/w_0(j)-(1-\beta)\). We have \(0\le R_j\le2\beta\). Indeed \(\alpha w_p(j)/w_0(j)=\alpha\cos^2(\pi/(2p))/(1-1/(pj))^2\) is at most \(1/(1-1/p)\). It is at least \(1-4/p\) by \(\cos^2 x\ge1-x^2\), \((1+1/p)^{-2}\ge1-2/p\), and \(p\ge3\). This proves nonnegativity when \(\beta<1\), and positivity suffices when \(\beta=1\). Also \(R_j\le\beta+1/(p-1)\le2\beta\). Even at \(j=\pm1\), the denominator \(1-1/(pj)\) is at least \(2/3\).

On a hit, proceed as follows.

1. With probability \(1/(p\beta)\), draw a uniform residue modulo \(p\) other than \(d\bmod p\). Draw its sinc lift \(k\) and return \(F(k)\).
2. Otherwise propose \(j\sim w_0\), accept with probability \(R_j/(2\beta)\), and repeat until accepted. Return \(F((jp-1)/2)\).

The mean acceptance in step 2 is \((\beta-1/p)/(2\beta)\ge1/3\). For \(p=3\) the probe covers its entire shell, giving \(\beta=1\). Step 1 contributes its required unconditional mass \(1/p\). Using (1) for the no-hit branch, the remaining output is the pushforward under \(j\mapsto F((jp-1)/2)\) of
\[
        (1-\beta)w_0(j)+R_jw_0(j)=\alpha w_p(j).
\]
This gives the exact prime-row observable law.

For \(F(k)=k\bmod3\) and \(3\nmid N\), the prime \(p\) equals \(1\) or \(-1\bmod6\), and the reference weights of \(j\) and \(-j\) are equal. Thus (1) holds. The reference probabilities in residue order \(0,1,2\) are \(4/9,1/9,4/9\). The middle class consists of odd multiples of three and has mass \(1/9\); reflection interchanges the other two. If \(3\mid N\), testing divisibility by three gives the two primes of the promised semiprime, so the prime row can instead be sampled directly.

For \(F(k)=\gcd(2k+1,M)\), (1) holds pointwise since \((M,N)=1\). The gcd can also be returned jointly with a public, efficiently evaluable real Dirichlet character \(\chi(2k+1)\) of modulus \(M\) with \(\chi(-1)=-1\). Multiplication by \(p\) preserves the gcd and multiplies the character by \(\chi(p)=\pm1\). In the negative case \(j\mapsto-j\) preserves the joint reference law after that sign change, including the zero character values.

## Completing the angular measurement

Set \(K=|I|\) and \(E=2(1+\lceil\log_2(2H)\rceil)^2\). In each trial, with probability \(1/(1+E)\) return a prime-row observable by the preceding procedure. Otherwise draw \(h\) uniformly from \(I\) with its factorization and \(r\) uniformly modulo \(h\). Restart if \(h\mid N\). At every other row accept with probability
\[
                  \frac{K|Q_h(r-d)|^2}{E(h-1)}.
\]
On acceptance, draw the sinc lift of \(r\) at \(h\) and return \(F(k)\). On rejection, restart the full trial.

To bound the coin, put \(g=(h,N)\) and \(s=h/g>1\). The phases \(Na/h\) of primitive residues \(a\bmod h\) reduce to nonzero residues modulo \(s\) with multiplicity at most \(g\). Geometric summation gives \(|D_B(v/s)|\le s/[2B\min(v,s-v)]\) for \(0<v<s\). Hence \(|Q_h(r-d)|\le(h/B)(1+\log h)\). Since \(K\le H\), \(h\le H\le B\) and \(h/(h-1)\le2\), the coin is at most one. The accepted mass of each background pair \((h,r)\) is exactly its desired unnormalized mass divided by \(1+E\). With \(S\) the combined mass of the rows \(h\nmid N\), total acceptance is \((1+S)/(1+E)\), and the expected trial count is at most \(1+E\).

The background coins are rational. Use \(BQ_h(s)=\sum_{a\mid h}a\mu(h/a)\#\{1\le b\le B:Nb\equiv s\bmod a\}\), where a linear congruence and integer division give each count, also when \(N\) is a nonunit modulo \(a\). Uniform factored rows come from Kalai's sampler by interval rejection, and their average divisor count is \(O(1+\log H)\) by summing multiples. The prime-row probes cost \(O(\log(2H))\) divisibility tests. Step 2 uses certified enclosures and fresh random bits for its real coin. To determine it to absolute error \(2^{-t}\), it suffices to evaluate the unscaled ratio to \(O(2^{-t}\beta)\), using \(O(t+\log(2p))\) fractional bits. The expected number of extra comparison bits is bounded. The sinc sampler has bounded mean proposals, polynomial expected bit work, and exponential tails for the bit length of its signed lift index. These estimates cover the exceptional residue zero, the word lengths of \(j,pj\), the evaluation of the specified \(F\), and the restarts within both proposals. [Squared-sinc lift and certified comparisons](joint-angular-and-spatial-fourier-power-sampling.md) · [Kalai's factored integer sampler](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

The output is the specified function of the angular label for the fixed phase \(d\). The symmetry in (1) is used only for the reference distribution, and the exact corrections account for the dependence on \(p\).
