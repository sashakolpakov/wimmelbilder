# Factoring from noisy central binomial decisions on random dyadic prefixes

Let \(L=\lceil\log_2(n+1)\rceil\) and \(B_n(u)=[n\mid {2u\choose u}]\). Choose \(s\) uniformly from \(0,\ldots,300L\) and then \(u\) uniformly from \(0,\ldots,2^s-1\). There is an absolute constant \(A\) such that query access to any fixed \(g_n(u)\in[0,1]\) satisfying
\[
                    \mathbb E_{s,u}|g_n(u)-B_n(u)|\le (L+2)^{-A}
 \tag{1}
\]
suffices to split every composite \(n\). The expected work and number of queries outside the cost of the answers are polynomial in \(L\). Queries have \(O(L)\)-bit indices and use the original modulus throughout each split. For Boolean readings (1) bounds the fraction of incorrect answers under the displayed public distribution. For real readings we charge access to the requested binary precision. Full factorization follows by verified recursion when (1) holds at each residual modulus.

The algorithm chooses its own queries to this repeatable function. Condition (1) describes the required accuracy under the public distribution. The uniform range \(u<n\) alone allows exponentially accurate constant answers on two families of rough inputs. [Original-range examples and a cyclic Fourier search](approximate-binomial-divisibility-and-hidden-prime-frequencies.md)

## A scale where the global decision usually equals one

Handle even inputs, primes and perfect powers with division, primality testing and integer roots. Trial division below uses a fixed polynomial cutoff in the bit length. We may assume each prime factor exceeds \(1000(L+2)^2\).

For every exact prime power \(q^b\parallel n\) write
\[
 d_q=\frac{\log n}{\log(q^b)},\qquad h_q=1+\log d_q,\qquad
 k_q=\left\lceil 2b+128(\sqrt{b h_q}+h_q)\right\rceil .
\]
Logarithms without a base are natural. In the analysis select \(p^a\parallel n\) maximizing \(q^{k_q+1}\) and put \(K=k_p,\ h=h_p\). Take a power of two \(W\in[p^{K+1}/8,p^{K+1}/4]\). All such scales are in the menu since \(h_q\le d_q\) and
\[
 (k_q+1)\log q\le (4+256 h_q)\log(q^b)\le260\log n.
\]
The algorithm tries the scales without knowing which \(p^a\) was selected. Each \(k_q\le260L\). Uniform \(u<W\) gives each residue modulo \(q^{k_q}\) probability at most \(2/q^{k_q}\), since \(W\ge q^{k_q+1}/8\ge q^{k_q}\).

Under uniform residues the number of strictly high digits among the first \(k_q\) base-\(q\) digits is binomial with success probability \((q-1)/(2q)\). Each such digit forces a carry when doubling, and the factorial valuation \(v_q({2u\choose u})\) counts all outgoing carries. With \(H=h_q\) and \(T=\sqrt{bH}+H\), the mean exceeds \(b\) by at least \(63T\), because \(k_q/(2q)<1/2\). Also \(k_q\le200(b+H)\) and \(T^2\ge H(b+H)\). Hoeffding's inequality and the factor two for the actual residue law bound local failure by \(2e^{-39H}\le d_q^{-2}/16\). Since \(\sum_{q\mid n}d_q^{-1}=1\), on this single scale
\[
                         \mathbb E_{u<W} B_n(u)\ge15/16. \tag{2}
\]
For the maximizing prime all positions above \(K\) vanish because \(2W<p^{K+1}\). Put
\[
 H_j(u)=[\{u/p^j\}>1/2],\quad x_j=2H_j-1,\quad
 X=\sum_{j=1}^K H_j .
\]
At every site where \(B_n=1\), \(X\ge a\). For full uniform residues modulo \(p^K\), conditionally on the previous digits, the next carry has probability either \((p-1)/(2p)\) or \((p+1)/(2p)\). Only the middle digit propagates the previous carry. Hence the physical law on \(u<W\) gives each sign vector at most \(2(1+1/p)^K2^{-K}\le 6\,2^{-K}\) probability.

## A polynomial detecting a missing part of the sign cube

We construct a multilinear polynomial \(P(x)\) on Boolean signs with constant coefficient \(c_0\ge1\), \(B_nP\le0\) on the physical grid, and \(\|P\|_{L^2(u<W)}\le (L+2)^{C_1}\) for an absolute \(C_1\).

If \(a<10^7h\), take \(P=\prod_{j=1}^K(1-x_j)\). Here \(K=O(h)\), the constant is one and \(B_nP=0\). Under the uniform sign law \(\mathbb E P^2=2^K\). The factor six above transfers the bound to the physical grid.

Otherwise use the orthonormal symmetric polynomials
\[
 Z_m=\binom Km^{-1/2}\sum_{|S|=m}\prod_{j\in S}x_j,\qquad
 m=\lceil 10^5h\rceil .
\]
Set \(R=Z_m-Z_{m-1}\) and \(P=(a-\tfrac12-X)R^2\), reducing \(x_j^2=1\) to make the polynomial multilinear. Its sign on \(B_n=1\) is nonpositive. Multiplication of \(Z_m\) by \(\sum x_j\) gives its higher and lower neighbors with coefficients \(\sqrt{(m+1)(K-m)}\) and \(\sqrt{m(K-m+1)}\), by counting insertions and removals of an index. The constant coefficient, equal to the mean under uniform independent signs, is
\[
 c_0=2a-1-K+\sqrt{m(K-m+1)}\ge1.
\]
Indeed \(m\le a\), \(K-m+1\ge a\), and \(K-2a+2<131\sqrt{ah}\) in this branch. 
For the second moment use the following fourth-moment estimate on the uniform cube. For any multilinear \(F=\sum_S b_S x_S\),
\[
                        \|F\|_4^2\le\sum_S3^{|S|}b_S^2 .
\]
Splitting \(F=U+x_KV\) gives \(\mathbb E F^4\le\|U\|_4^4+6\|U\|_4^2\|V\|_4^2+\|V\|_4^4\). Its square root is at most \(\|U\|_4^2+3\|V\|_4^2\), so induction proves the estimate. In particular \(\|R\|_4^2\le4\cdot3^m\). Bounding the remaining linear factor by \(a+K+1\) and using physical domination by six gives the claimed polynomial second-moment bound. All bounds are uniform because \(h\le1+\log L\).

## Applying the error guarantee before the Fourier expansion

In this section means are uniform over \(u<W\). Condition (1) bounds \(\varepsilon=\mathbb E|g_n-B_n|\) by \((300L+1)(L+2)^{-A}\) because the error at each scale is nonnegative. Choose \(A\) so large that \(\varepsilon\le1/16\) and \(\sqrt\varepsilon(L+2)^{C_1}\le1/16\). Since both readings lie in \([0,1]\), Cauchy–Schwarz, (2), and \(B_nP\le0\) give
\[
                 \mathbb E g_n\ge 7/8,\qquad \mathbb E[g_n P]\le1/16. \tag{3}
\]
The second-moment bound is why an inverse-polynomial failure rate suffices for the comparison in (3).

## Smoothing with polynomial order

Write \(S(t)=2[\{t\}>1/2]-1\) and let \(S_F\) be its convolution with the normalized Fejér kernel of integer order \(F\). It has degree less than \(F\), zero constant coefficient and supremum at most one. In the multilinear polynomial \(P\), replace every sign \(x_j\) by \(S_F(u/p^j)\) to obtain \(P_F(u)\). Equivalently, independently translate the \(j\)-th coordinate by a random \(\theta_j\) drawn from the kernel. Multilinearity makes \(P_F(u)\) the expectation of \(P((S(u/p^j-\theta_j))_j)\) at fixed \(u\).

For any fixed shifts the translated vector still has physical density at most six relative to the uniform sign cube. Conditional on the lower digits, the next coordinate ranges over a translated grid of odd order \(p\). Its open upper half-interval and the complement each contain at most \((p+1)/2\) points, including when one seam is hit. Iteration and the bound \(W\ge p^K\) give the density claim. Fix a polynomial \(Z=(L+2)^{C_2}\) bounding both the uniform-cube \(L^2\) norm of \(P\) and its physical \(L^2\) norm for every set of shifts.

A translation by \(t\) crosses a square-wave seam on at most \(2\|t\|+4/p^j\) of the uniform grid of order \(p^j\), including endpoints. The actual residue law is at most twice uniform. The Fejér kernel is bounded by \(\min(F,1/(4F\|t\|^2))\), so its expectation of \(\|t\|\) is \(O((1+\log F)/F)\). Thus the probability that any sign changes under the joint physical and shift law is at most \(C_3 K((1+\log F)/F+1/p)\). Off that event the two evaluations of \(P\) agree. Cauchy–Schwarz gives
\[
 \mathbb E_{u<W}|P_F(u)-P(x(u))|
 \le 2Z\sqrt{C_3K((1+\log F)/F+1/p)} .
\]
Choose \(F=\lceil(L+2)^{C_4}\rceil\) with an absolute constant large enough to make this at most \(1/16\) when \(p>F\). The polynomial trial-division cutoff will cover \(F\).

## A band with detectable Fourier energy

View the smoothed polynomial on \(K\) independent unit circles. Its constant coefficient is \(c_0\) by multilinearity and the zero mean of \(S_F\). Its squared coefficient norm is at most \(Z^2\). Before smoothing, independent uniform circles give independent uniform signs, and probability convolution contracts the \(L^2\) norm. Partition its nonconstant terms by the first active coordinate \(j\) and its signed harmonic \(\ell\). Each group \(G\), evaluated on the physical coordinates, has frequencies within \(B=2F/p^{j+1}\) of \(\xi_0=\ell/p^j\), by summing the geometric tail of the later harmonics. There are fewer than \(2KF\) groups. By (3) and the smoothing bound,
\[
                         c_0\,\mathbb E g_n-\mathbb E[g_n P_F]\ge3/4 .
\]
Some group therefore has \(|\mathbb E[g_nG]|\ge\beta\), where \(\beta=1/(8(260L+1)F)\) is public.

Distinct formal frequency vectors remain distinct modulo one on the full period \(p^K\) when \(p>8F\). A nonzero difference with first active coordinate \(i\) has leading magnitude at least \(1/p^i\), later terms totaling at most \(4F/p^{i+1}\), and total magnitude less than one. Orthogonality and the torus coefficient bound yield \(\|G\|_{2,p^K}\le Z\) in normalized counting measure. With \(e(t)=\exp(2\pi i t)\), the same orthogonality gives
\[
            \|G(u+1)-e(\xi_0)G(u)\|_{2,p^K}\le2\pi B Z
\]
by the frequency bound on each term. Both mean squares on \(u<W\) are at most twice their values on the full period.

Use a taper on the test function \(G\). Set \(\lambda=(\beta/(32Z))^2\), take \(W\ge1/\lambda\) at the selected scale by trial division, and let
\[
 w(t)=\min\{1,t/(\lambda W),(W-t)/(\lambda W)\},\qquad 0\le t\le W.
\]
The fraction of indices with \(w(u)<1\) is at most \(2\lambda+2/W\). Thus \(v=wG\) has \(|\mathbb E[g_nv]|\ge\beta/2\) by Cauchy–Schwarz and \(\|G\|_{2,W}\le\sqrt2 Z\). View \(v\) on the cyclic group of order \(W\). Since \(w(W)=w(0)=0\), the cyclic seam obeys the same finite-difference estimate as the interior. The product rule and the Lipschitz bound on \(w\) give
\[
 \|v(u+1)-e(\xi_0)v(u)\|_{2,W}
      \le 12Z\big(B+1/(\lambda W)\big).
\]
Let \(\Delta=32Z(B+1/(\lambda W))/\beta\). The Fourier multiplier on the left has magnitude at least \(4\|k/W-\xi_0\|\). Parseval bounds the \(L^2\) norm of the Fourier tail of \(v\) outside the \(\Delta\)-band by \(3\beta/32<\beta/8\). Since \(g_n\) is real, \(|\mathbb E[g_nv]|=|\langle g_n,v\rangle|\). Cauchy–Schwarz in frequency space, using \(\|g_n\|_2\le1\) and \(\|v\|_2\le\sqrt2 Z\), shows that the true energy of \(g_n\) in the band is at least \((\beta/(8Z))^2\). These energies use the normalized cyclic Fourier transform.

The inequality \(W\ge p^{K+1}/8\) gives, for every possible leading level \(j\le K\),
\[
        1/W<\Delta\le Q/p^{j+1},\qquad
        Q=(32Z/\beta)(2F+8/\lambda).
\]
All of \(F,Z,\beta^{-1},\lambda^{-1},Q\) have polynomial upper bounds in \(L\), fixed independently of the factors. Trial division through the maximum of \(100Q,16F,\lambda^{-1},1000(L+2)^2\) meets every preceding requirement and ensures \(\Delta<1/16\) on the remaining inputs.

## Recovering the prime from an interval

At each public scale \(W\), bisect integer frequencies in \([0,W)\) down to singletons. The order \(W\) is a power of two. Some level has cell length between \(2W\Delta\) and \(4W\Delta\). At most three cells there meet the band, including periodic wrap. At least one has energy greater than \(e_*=(\beta/(32Z))^2\). Its ancestors all have at least that energy. One nonadaptive bank of paired queries estimates all node energies to additive \(e_*/4\) with probability at least \(3/4\) and uses polynomially many samples and bit operations in \(L\) per visited node. The estimator uses dyadic importance sampling of the difference of two marginally uniform addresses. At even order place the antipodal shift in one bin. The order-one scale can be skipped because the useful scale exceeds the trial-division cutoff. [Interval-energy algorithm and rounding bounds](approximate-binomial-divisibility-and-hidden-prime-frequencies.md)

Keep each visited node with estimated energy at least \(e_*/2\), visit its children, and abort the search at that scale if any level retains more than \(4/e_*\) nodes. Parseval guarantees the cap on the simultaneous good event. Test the centers of retained nodes at every level. At the useful node its midpoint \(y\), in cycles per index and centered at zero, is within \(5\Delta\) of \(\ell/p^j\). The trial cutoff ensures the signed neighborhood stays away from zero and the wrap points. Hence, with \(b=|\ell|\),
\[
 \big|\,|y|-b/p^j\,\big|\le 5Q/p^{j+1},
 \qquad \left|(b/|y|)^{1/j}-p\right|\le10Q.
\]
For the second inequality the relative error against \(b/p^j\) is at most \(5Q/(bp)<1/2\). Taking the reciprocal \(j\)-th root changes the value by a relative error no larger than twice this. At each nonzero midpoint test every \(1\le b\le F,\ 1\le j\le260L\) and take gcds with the integers within the indicated radius, allowing one extra unit for flooring. Since \(y\) is rational, floor the center by taking the integer \(j\)-th root of \(\lfloor b/|y|\rfloor\). Under (1) a full pass over the scales finds a verified divisor with probability at least \(3/4\). Fresh passes give expected polynomial work. The algorithm uses only public scales and trial bounds. Knowing the factors conversely evaluates the bit exactly in polynomial time by the factorial valuation formula.

## A randomized bit with average evaluation cost

The same reduction works if each invocation returns a fresh randomized bit \(Y(u)\), has expected running time \(\mu_n\) under the public law of (1), and has error probability at most \((L+2)^{-A}\) under that law including its internal randomness. Separate invocations use independent internal coins, including when an index occurs twice. Put \(g_n(u)=\mathbb E[Y(u)\mid u]\). Since \(B_n\) is a bit, (1) holds for this \(g_n\). In the energy estimator replace each product of two real readings by the product of two independently obtained bits at the prescribed addresses. Its conditional expectation is the required product and the same concentration bound holds across independent pairs. The bank is chosen before the answers, so all interval estimates may still reuse it.

At scale \(W\), each address in a pair is marginally uniform on \([0,W)\). The mean cost of a call on this prefix is at most \((300L+1)\mu_n\) by the mixture definition. This bounds the total expected evaluation cost of a full pass by linearity even when the two address costs are correlated. A pass has success probability at least \(3/4\). Fresh passes cost their unconditional mean divided by their success probability up to the first verified split, also when success and cost within a pass are correlated. Thus the expected total work per split is at most \((1+\mu_n)\operatorname{poly}(L)\). In particular, both accuracy and running time of a candidate randomized decision procedure can be established on this single public distribution for each input.

A randomized decision procedure with the accuracy in (1) and mean time \(L_n[1/4,O(1)]\) under that same public distribution would therefore give verified all-input factorization at the target scale. Producing such a procedure from the unfactored input remains open.
