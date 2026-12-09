# The largest whole prime power from a logarithmic reading of one replica lag

For odd \(n\) with at least two distinct prime factors set \(L=\lceil\log_2(2n)\rceil\) and \(m=64n^2\). Use the globally normalized same-low law of two replicas at this written power and let \(W=2(J_1-J_2)\bmod n\). Either all lows or only unit lows can be used. An integer within \(8L\) of the binary logarithm of either statistic
\[
             A=\Pr(W\ne0),\qquad Z=1-\Phi_n(1)=\mathbb E[1-\cos(2\pi W/n)]
\]
suffices to compute the largest whole prime power \(D_*\parallel n\) deterministically in polynomial bit work. The reading itself takes \(O(L)\) written bits. Conversely, the factors suffice to produce it in polynomial bit work. This precision specifies the logarithm of the deficit, which can be exponentially smaller than the error of a conventional additive approximation to the characteristic. [Replica law, coordinates and both normalizations](all-low-replicas-and-their-folded-binomial-characteristics.md#exact-aliases-and-the-unit-subtraction)

## The largest disagreement weight

For a whole component \(D=p^e\parallel n\) write the local triple in centered representatives \(r,x,y\). Each local weight before normalization is
\[
       [\cos(\pi(x+r/D)/D)\cos(\pi(y+r/D)/D)]^{2m}.
\]
For unit lows only \(p\nmid r\) is allowed. The triples are independent across components, and \(W=\sum_D(n/D)(x-y)\bmod n\). Thus \(W=0\) exactly when all components agree.

At fixed \(r\) the largest cosine occurs at \(x=0\); its best distinct partner is the neighboring integer in the direction of \(-r\), with either neighbor at zero. The maximum product at distinct sites is
\[
            [\cos(\pi/D)+\cos(\pi(1-2|r|/D)/D)]/2 .
\]
It increases with \(|r|\). The maximizing \(|r|=(D-1)/2\) is a unit for every odd prime power. The unrestricted largest product occurs at \(x=y=0\) and the allowed row nearest zero. The ratio of these two maximal products before exponentiation is
\[
 b_A(D)=[\cos(\pi/D)+\cos(\pi/D^2)]/2,\qquad
 b_U(D)=b_A(D)/\cos^2(\pi/D^2)
\]
in the all-low and unit-low cases respectively. Both ratios lie strictly between zero and one. With \(b\) denoting the applicable function and \(q_D=\Pr(x\ne y)\), comparison of each positive sum with its maximal term and its at most \(D^3\) sites gives
\[
                 D^{-3}b(D)^{2m}\le q_D\le D^3 b(D)^{2m}.                 \tag{1}
\]

## Recovering the complementary cofactor

Use the same expressions as real functions of \(v\ge5\). Their derivatives satisfy
\[
  (\ln b_A)'(v)\ge\frac{\pi\sin(\pi/v)}{2v^2}\ge\frac{\pi}{v^3},\qquad
  (\ln b_U)'(v)\ge\frac{\pi}{v^3}(1-4\tan(\pi/v^2))\ge\frac{\pi}{3v^3}.
\]
For the first bound the sum of the two cosines is at most two. The last uses \(\tan(\pi/25)<1/6\). For the remaining odd size, \(b_A(3)<b_A(5)\) by monotonicity and \(b_U(3)<0.86<0.89<b_U(5)\) by \(\cos(\pi/3)=1/2\), \(\cos t\ge1-t^2/2\) and \(\pi<22/7\). Every input in the claim has \(D_*\ge5\).

We have \(q_{D_*}\le A\le\sum_D q_D\). Every nonzero residue further satisfies \(1-\cos(2\pi W/n)\ge8/n^2\). It follows that
\[
   n^{-3}b(D_*)^{2m}\le A\le L n^3 b(D_*)^{2m},\qquad
   8n^{-5}b(D_*)^{2m}\le Z\le2L n^3 b(D_*)^{2m}.                     \tag{2}
\]
Either logarithm is within \(5L\) of \(2m\log_2 b(D_*)\).

Search over the integer complementary cofactor \(j\in[1,\lfloor n/5\rfloor]\) and put \(H(j)=2m\log_2 b(n/j)\). The chain rule gives
\[
             -H'(j)\ge\frac{2\pi m}{3\ln(2)\,n(n/j)}
                    \ge\frac{2\pi m}{3\ln(2)\,n^2}>100 .
\]
Thus consecutive candidates remain separated even when the largest component is close to \(n\). Compute deterministic rational values \(h(j)\) within one of \(H(j)\). Ordinary sine, cosine and logarithm evaluation with \(O(\log m+L)\) absolute precision bits and polynomial calculation guards suffices, since the arguments of the logarithm stay bounded away from zero. The approximations are strictly decreasing. Given the reading \(y\), binary search for all indices satisfying \(|h(j)-y|\le14L+2\). This is a single interval with \(O(1+L)\) integers and contains \(n/D_*\) by (2).

For each index test that \(j\mid n\), that \(n/j\) is a prime power, and that it is coprime to \(j\). These are polynomial-bit tests. The largest qualifying \(n/j\) is exactly \(D_*\) because every qualification is a whole prime power of the input. Repeating on the complementary input factors the integer. Handle powers of two, primes and perfect powers by their usual tests. In the reverse direction, with the factors supplied, approximate \(2m\log_2 b(D_*)\) within one and round to an integer. Inequality (2) gives the promised \(8L\) accuracy. The integer has absolute value \(O(m+L)\) and hence \(O(L)\) binary digits.

In particular the ordinary binary exponent of a factor-two estimate of the deficit would suffice. Producing that exponent on an unfactored input is the unacquired operation. The extremal-row calculation and complementary-cofactor search arose in discussion of the [nonzero and harmonic conditional laws](conditional-and-harmonic-tilts-of-global-replica-lags.md).
