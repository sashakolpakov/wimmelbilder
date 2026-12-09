# Exact joint sampling in a distant angular band

Let \(N\ge3,\ H,K\ge1\) be integers, \(D>4H\) a supplied odd prime, and \(S\subseteq\mathbb Z/D\) a nonempty fixed set of known size \(s\) with an exact uniform sampler. Consider the event
\[
       E=\{K\le k<2K,\ [k]_D\in S\}.
\]
If \(K\ge8DH\), an exact draw of both Fourier labels \((h,k)\) conditional on \(E\), including the prime factorization of \(h\), takes \(O(1)\) expected proposals. Each proposal takes expected bit work polynomial in the written integer lengths plus the cost of one draw from \(S\). The same algorithm takes \(O(R^5)\) expected proposals for \(R=\max(1,\lceil DH/K\rceil)\) whenever \(64R\le H\). All constants are absolute. Both results hold for each prescribed \(S\), down to a singleton.

## The proposal and its envelope

Set \(W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)}\), \(A(x)=xW(x)\). The unnormalized row mass is \(S_h=A(h/H)^2\varphi(h)/h\) with \(\sum_h S_h\asymp H\). Given \(h\), write \(y=N-k\bmod h,\ r=[N-y]_h\). The probability of \(y\) is \(c_h(y)^2/(h\varphi(h))\), with \(c_h\) the Ramanujan sum. At each prime power \(u^a\parallel h\) independently choose zero with probability \(1-1/u\), otherwise choose \(u^{a-1}v\) with \(v\) uniform in \(1,\ldots,u-1\). Combine the residues by CRT. Given \(r\), the lift \(k\equiv r\bmod h\) has probability \(\operatorname{sinc}^2(k/h)\), where \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\) with value one at zero. Every \(k\) in our band is positive. [Derivation of the joint law](joint-angular-and-spatial-fourier-power-sampling.md)

1. Choose one of two channels with probability \(1/2\) each. In the ordinary channel draw \(t\ge0\) with probability \(2^{-t-1}\), take a uniform factored \(h\) in \(tH<h\le(t+1)H\), and restart if \(D\mid h\). In the other channel draw \(j\ge1\) with probability \(2^{-j}\), and put \(h=Dj\) with its factorization. One may factor \(j\) by trial division up to \(j\) since all its moments are bounded. Write \(q_h=2^{-t-2}/H\) for a surviving ordinary row and \(q_h=2^{-j-1}\) for a row in the other channel. These are unconditional subprobabilities per proposal, including the channel choice. A uniform factored integer up to \((t+1)H\), rejected unless above \(tH\), costs \(t+1\) such draws on average. [Kalai's factored-integer sampler](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)
2. Generate \(r\) by the row's CRT law. Independently draw \(b\) uniform in \(S\). Count the \(n\) integers in \([K,2K)\) congruent to \(r\bmod h\) and \(b\bmod D\). The count uses CRT and two integer divisions. If \(D\mid h\), compatibility means \(r\equiv b\bmod D\), and the progression then has step \(h\). Otherwise its step is \(Dh\). Restart if \(n=0\), else draw \(k\) by a uniform rank in this progression.
3. Accept with probability \(L/E_0\), where
\[
 L=\frac{S_h}{q_h}\,s n\,\frac{h^2\sin^2(\pi r/h)}{\pi^2 k^2},
 \qquad E_0=32s\left(\frac{H^2}{DK}+\frac{H^3}{K^2}\right).
 \tag{1}
\]
Restart on rejection. Each output determines its channel, \(r\) and \(b\). Multiplication by their proposal probabilities leaves its original unnormalized joint weight divided by \(E_0\). In particular, taking \(b\) independently also on the \(D\mid h\) channel accounts for membership using only the sampler for \(S\).

Here are explicit bounds on all rows, including the infinite tail. For \(x=h/H\), \(A(x)^2=x(1+x)^2e^{-2\pi(x+1/x)}\le4e^{-2x}\). For \(x\le1\) the polynomial is at most four, and for \(x\ge1\) it is at most \(4x^3\le4e^{3x}\). In the ordinary channel \(t\le x\), so \(S_h/q_h\le16H e^{-x}\). Since \(n\le K/(Dh)+1\) and \(x e^{-x},x^2e^{-x}\le1\), the ordinary \(L\) is at most \(E_0/2\). In the other channel \(j\le x\), hence \(S_h/q_h\le8 e^{-x}\), and \(n\le K/h+1\). Here \(x\ge D/H\), so \(h e^{-x}\le H^2/D\) and \(h^2 e^{-x}\le H^2\). These estimates give \(L\le E_0\) on this channel as well.

The acceptance comparison uses an independent uniform binary real and certified absolute enclosures. The rational prefactors, including \(q_h^{-1}\) and \(E_0^{-1}\), have bit lengths polynomial in the written input lengths and the drawn \(t\) or \(j\). Reduce the sine phase modulo its period. An exponential smaller than the work tolerance after all prefactors can be bounded directly by its tail. Computing the acceptance probability to \(b'\) absolute bits therefore takes polynomial bit work in these quantities and \(b'\). The conditional chance of requiring another precision stage is \(O(2^{-b'})\). Geometric block lengths pay for integer generation and precision in expectation. If \(Z_E\) denotes the unnormalized mass on \(E\), the mean total cost is the mean cost of one proposal times \(E_0/Z_E\), by independent restarts.

## Uniform lower bounds for the band mass

First suppose \(K\ge8DH\). For every even \(h\in[H,2H]\) and each \(b,r\), the compatible progression contributes at least \(K/(2Dh)\) terms because \(D>2H\) and \(K/(Dh)\ge4\). Each term has squared sinc at least \(h^2\sin^2(\pi r/h)/(4\pi^2K^2)\). Given the odd components of \(y\), its two possible components at \(2^a\parallel h\) have equal mass. The corresponding two \(r\)'s differ by \(h/2\bmod h\), so their mean squared sine is \(1/2\). Thus the conditional angular mass on each such row is \(\gg s h/(DK)\).

The even rows in this range have \(\sum S_h\gg H\). Indeed \(A(x)^2\) is bounded below on \([1,2]\), \(\varphi(2j)/(2j)\ge\varphi(j)/(2j)\), and \(\sum_{T\le j\le 2T}\varphi(j)/j\gg T\) for \(T\ge1/2\). The last bound follows from Möbius summation with main term \(T/\zeta(2)\) and error \(O(\log(2+T))\) for large \(T\), and positivity on the bounded range. Consequently
\[
 Z_E\asymp\frac{sH^2}{DK},\qquad \Pr(E)\asymp\frac{sH}{DK}.
 \tag{2}
\]
The upper bound follows from (1). Dividing \(E_0\) by the lower bound proves the constant proposal count.

For the thinner band let \(64R\le H\). By Bertrand's postulate there is a prime \(\ell\in[8R,16R]\). It is used only for the proof. Restrict to \(h\in[H,2H]\) divisible by \(\ell\). Their total row mass is \(\gg H/\ell\) by the same totient average and \(\varphi(\ell j)/(\ell j)\ge(1-1/\ell)\varphi(j)/j\). Fix every local component of \(y\) except the one at \(\ell^a\parallel h\). The remaining possibilities give \(\ell\) residues \(r\bmod h\) equal modulo \(h/\ell\), each with conditional probability at least \(1/(\ell(\ell-1))\).

Fix \(b\in S\). Combining all these residues with \(k\equiv b\bmod D\) gives one progression of step \(Dh/\ell\). The ratio \(u=K\ell/(Dh)\) is at least \(4\), so the band contains at least \(\lfloor u\rfloor\) consecutive terms. The phases \(k/h\bmod1\) of neighbors differ by \(D/\ell\bmod1\), of distance at least \(1/\ell\) from an integer because \(\ell<D\). In each disjoint pair at least one phase has distance at least \(1/(2\ell)\) from an integer, yielding squared sine at least \(1/\ell^2\). There are \(\gg u\) such terms. Incorporating their CRT probabilities, each fixed \(b\) contributes angular mass at least
\[
       c\,\frac{K\ell}{Dh}\frac{1}{\ell^2}
                   \frac{h^2}{K^2\ell^2}
         =c\,\frac{h}{DK\ell^3}.
\]
This holds for every fixing of the other components. Summing over \(b\), then over the restricted rows, gives \(Z_E\gg sH^2/(DK R^4)\). As \(E_0\ll (sH^2/(DK))(1+R)\), the expected proposal count is \(O(R^5)\). In particular, when \(H\asymp\sqrt N\), the written input lengths and the mask sampling cost are at most \(\exp(O(Q_N))\), and \(R\le\exp(O(Q_N))\) with \(Q_N=o(\log N)\), the thinner-band draw also costs \(\exp(O(Q_N))\).

## Spatial gcd at a semiprime

Let \(N=pq\) for distinct odd primes \(p<q\) and \(D\nmid N\). For \(u=p,q\), the ordinary rows with \(u\mid h\) contribute at most
\[
 C s\sum_{u\mid h}e^{-2h/H}
 \left(\frac{h}{DK}+\frac{h^2}{K^2}\right)
 \ll \frac{s}{u}\left(\frac{H^2}{DK}+\frac{H^3}{K^2}\right)
\]
to \(Z_E\), using the progression count and \(\sin^2\le1\). At a row divisible by \(D\), a fixed \(r\) can match at most one \(b\). Use \(K/h+1\) lifts and sum over \(Du\mid h\). The bound is \(O((H^2/K+H^3/K^2)/(Du))\), within the same estimate. Both sums use \(\sum_{a\mid h}h^j e^{-2h/H}\ll_j H^{j+1}/a\), obtained by bounding \((h/H)^j e^{-h/H}\) and summing the remaining exponential.

Division by (2) gives \(O(1/p)\) for a proper spatial gcd on a broad-band output, at every height. At the matched height \(H\le p<2H\), the single row \(h=2p<4H<D\) has \(S_h\gg1\) and \(\gcd(h,N)=p\). For this row \(K/(Dh)>2\), so the preceding broad-band progression count and the equal 2-adic pairing give conditional angular mass \(\gg s h/(DK)\). This yields the matching \(\Omega(1/p)\) conditional spatial-gcd probability. In the thinner regime the lower estimate for \(Z_E\) yields the upper bound \(O(R^5/p)\) for the same readout. On balanced semiprimes, whenever \(R=N^{o(1)}\), this is at most \(N^{-1/2+o(1)}\). These estimates concern the spatial gcd of a conditional draw in the specified positive band.
