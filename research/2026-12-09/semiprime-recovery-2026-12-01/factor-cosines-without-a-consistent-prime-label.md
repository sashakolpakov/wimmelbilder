# Factor cosines without a consistent prime label

Let \(N=pq\) for distinct odd primes and let \(B\) range over small odd primes coprime to \(N\). A reading releases a uniform lag label \(t\bmod B\) and a real response of absolute value at most one. Denote its actual conditional mean by \(g_B(t)\). The following criterion permits the reading to switch between the two factors even within one grid.

## A sufficient accuracy criterion

Write \(x(t)=\cos(2\pi pt/B)\), \(y(t)=\cos(2\pi qt/B)\), and let \(I_t\) be the closed interval with these endpoints. Suppose that on each grid
\[
                  \mathbb E_t\,\mathrm{dist}(g_B(t),I_t)\le 1/16.
\]
At least one of \(p,q\bmod B\) then has cosine correlation at least \(1/16\) with the reading. If \(p\equiv\pm q\bmod B\), both cosines coincide and the correlation with that cosine is at least \(1/2-1/16\).

In the other case orthogonality gives \(\mathbb E(x+y)^2=1\). Applying it at the doubled frequencies gives \(\mathbb E(x^2-y^2)^2=1/4\). Clipping \(g_B\) onto \(I_t\) gives a function \(h\) with
\[
 h(x+y)\ \ge\ \frac{(x+y)^2-|x^2-y^2|}{2}.
\]
Cauchy–Schwarz bounds the mean of the absolute value on the right by \(1/2\). Undoing the clipping costs at most \(2\mathbb E|g_B-h|\), so \(\mathbb E[g_B(x+y)]\ge1/8\). The case of coincident cosines follows directly from \(\mathbb E x^2=1/2\). No distribution over the choice of endpoint was used.

## Recovering an integer from the scores

The decoder only uses the consequence that on each grid some \(k\in\{\pm p,\pm q\}\bmod B\) scores at least \(1/16\). Use independent draws at each grid and reuse each draw for every candidate \(k\). Hoeffding's inequality and a union bound pay \(O(\log(\sum B))\) draws per grid for simultaneous absolute score error \(1/64\) with probability at least \(7/8\), including fixed-precision cosine evaluation by allocating half of the error to it. Retain nonzero residues with estimated score at least \(1/32\). A genuine factor residue survives. Every retained true score is at least \(1/64\). Parseval for the normalized discrete Fourier transform of \(g_B\), whose absolute value is at most one, bounds the list length by \(D=4096\). Abort an attempt if its observed list exceeds \(D\).

Replace each retained \(k\) by \(v=(k+Nk^{-1})^2\bmod B\). Each transformed list contains the residue of the **same** integer \(w=(p+q)^2\). In particular, finding \(q\) on one grid and \(-p\) on the next produces compatible residues. Form the monic product of \(X-v\) on each list and pad its degree to \(D\) by multiplying by a power of \(X\). Combine coefficients by CRT to give a monic \(P\bmod M\), \(M=\prod B\). Take successive odd primes until \(M>(2(N+1)^2)^{2D}\), testing gcds along the way. Their maximum is \(O(\log N)\) with an absolute constant depending on \(D\), by Chebyshev's prime-product bound. Then \(P(w)=0\bmod M\) and \(0<w<M^{1/(2D)}\). The univariate monic small-root theorem lists the roots in that range in polynomial bit cost for fixed \(D\). Test for a square \(w\), extract its positive square root \(s\), and check the roots of \(X^2-sX+N\) by integer arithmetic. Independent attempts with verification give constant expected repetitions. These constants establish asymptotic cost. [Coppersmith's univariate theorem](https://cr.yp.to/bib/2001/coppersmith.pdf#page=1) · [Earlier fixed-grid reconstruction](rational-width-parity-and-factor-residues.md)

Thus a uniformly paid expected \(L_N[1/4,O(1)]\) cost per independent response would suffice for this semiprime problem. One instance of the *ideal* mean arises from six public convolutions of the symmetric signed character source. At its resolving bandwidth, for \(p,q>400\), the normalized unconditioned correlation at the rounded lag lies within \(0.018+\pi/\min(p,q)<1/16\) of \(I_t\). The known public estimator requires \(O(\sqrt N)\) draws at constant accuracy on balanced inputs. Its precision and repeated draws are part of the cost. [Convolution and estimator](anonymous-character-convolution-and-its-energy.md)

The earlier public character predictor illustrates the need for two-factor information beyond a quadratic class. On a prime \(B\equiv1\bmod4\) with \((N/B)=-1\), put \(g_B(0)=1\) and \(g_B(t)=-(t/B)\) elsewhere. Since the two Legendre symbols of the factors at \(B\) are opposite, the two cosine scores sum to \(2/B\) by the quadratic Gauss sum. Their folded classes are distinct since \((-1/B)=1\). The clipping proof therefore gives \(\mathbb E\,\mathrm{dist}(g_B(t),I_t)\ge1/8-1/B\), which exceeds \(1/16\) for \(B>16\). This computation concerns that particular public response. [Public quadratic predictor](public-quadratic-random-lag-predictor.md)
