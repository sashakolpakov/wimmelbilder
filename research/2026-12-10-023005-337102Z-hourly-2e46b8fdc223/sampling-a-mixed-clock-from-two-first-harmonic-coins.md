# Sampling a mixed clock from two first-harmonic coins

Fix an odd integer \(n\ge3\), let \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), and select **one** level \(m=2^j\), \(1\le j\le L\). Put \(e(u)=\exp(2\pi i u)\) and \(\theta=B/m\). The following observations at this same input and level simulate one another exactly, in expected \(\operatorname{poly}(L)\) bit work and calls.

1. Independently on each request, supply a coin of either requested bias \((1+\kappa\cos(2\pi\theta))/2\) or \((1+\kappa\sin(2\pi\theta))/2\).
2. Supply the full canonical residue \([W]_A\) of the time of the \(K\)-th independent rate-\(1/B\) success, at the original product period \(A=dq_j\).

Here \(0<\kappa<1\) is a fixed known calibration, for instance a fixed rational. A real calibration can be used when its digits are computable in polynomial time. Constants may depend on the calibration. The two primitive coins are separately requested observations on fresh tapes. This theorem uses no phase readings at other levels. It also applies to a single agreement bit at selectable rotations, as specified below. The proof combines a recursive estimator for higher harmonics from the two coins, suggested independently in the discussion, with the positive Gaussian and exact waiting-time correction from the [blurred-phase sampler](sampling-a-critical-clock-from-one-blurred-totient-phase.md).

For reference, the original public parameters satisfy, for all sufficiently large \(n\),
\[
  32n\sqrt K\le A\le128n\sqrt K,\qquad K\gg n^4,\quad
  K/A=t+1/m+\xi,\qquad t\in\mathbb Z,\quad |\xi|\le C d^2/n^2 .
\]
Here \(d\) is the least power of two at least \(L^2\), and \(K,A,t,\xi\) have \(O(L)\)-bit descriptions. A fixed finite initial range is treated with complete factors and direct draws. [Original periods and quota](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#a-pair-of-clock-periods-for-each-dyadic-frequency)

## A bounded observation at any harmonic

We use exact linear Bernoulli amplification. For a fixed known multiplier \(a>1\), a source coin of probability \(p\) with \(ap\le1-\epsilon\) yields an \(ap\)-coin at constant expected cost for fixed \(a,\epsilon>0\). Thinning handles multipliers at most one. Fixed rational multipliers suffice in the recursion below. Computable fixed real multipliers with polynomial-time precision can also be used in the coin race. The drift and barrier estimates for bit work are given in the [bounded odds-walk implementation](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin). [Huber's linear Bernoulli factory, Theorem 1](https://arxiv.org/pdf/1308.1562#page=4)

Specifically, suppose \(q=D(p-d_0)\), \(D>1\), \(d_0=(D-1)/(2D)\), and \(q\) stays in a fixed compact subinterval of \((0,1)\). First amplify \(1-p\) by \(1/(1-d_0)\). Its result has probability \(1-q/[D(1-d_0)]\) bounded away from one. Complement this coin and amplify by \(D(1-d_0)\) to obtain \(q\), again with a fixed upper gap. This realizes the subtraction without trying to subtract one sampled bit from another.

Choose a fixed rational \(0<c\le\min(1/8,\kappa/2)\). For every positive integer \(h\) we can draw \(X_h\in\{1,-1,i,-i\}\) with \(\mathbb E X_h=c\,e(h\theta)\), using expected \(\operatorname{poly}(h+1)\) calls and bit work (apart from the cost of a supplied call). For \(h=1\), choose the real or imaginary axis fairly. Use the corresponding primitive sign with probability \(2c/\kappa\) and a fair sign otherwise. At any \(h>1\), put \(a=\lfloor h/2\rfloor\), \(b=\lceil h/2\rceil\). A product of independent \(X_a,X_b\) has expectation \(c^2 e(h\theta)\), also when \(a=b\). Choose the output axis fairly and keep it fixed while producing its sign. A fresh product gives a sign of mean \(c^2 v\) on that axis by using its sign if it lies on the axis and a fair sign if perpendicular. Here \(v\) is the corresponding component of \(e(h\theta)\). Its head probability is \(p=(1+c^2v)/2\). The required head probability \(q=1/2+cv\) lies in \([3/8,5/8]\). Apply the affine construction with \(D=2/c\) and use fresh independent products at **every** input flip it requests. This yields the asserted expectation after averaging over the chosen axis.

Each recursion level makes a bounded expected number of independent calls to its two children, uniformly in the phase, with constant expected auxiliary work apart from the indices. There are at most \(\lceil\log_2 h\rceil\) levels, so the cost bound follows by induction, including index arithmetic. In particular \(X_h/c\) is a uniformly bounded unbiased complex observation at harmonic \(h\).

## Inserting the observation into the clock sampler

Here are the changes needed to pay the numerical harmonic cost. On \(n/(L+1)\le x\le n\) put \(\alpha_x=2\pi^2 Kx(x-1)/A^2\). Then \(\alpha_x\ge a_0/(L+1)^2\) and \(|\alpha_x'|=O(1/n)\). The wrapped Gaussian density \(f_{\alpha}(u)=\sum_{r\in\mathbb Z}\exp(-\alpha r^2)e(ru)\) satisfies
\[
 \log f_\alpha(u)=c_0(\alpha)+2\Re\sum_{h\ge1} b_h(\alpha)e(hu),\qquad
 b_h(\alpha)=\frac{(-1)^{h+1}e^{-h\alpha}}{h(1-e^{-2h\alpha})},
 \qquad c_0(\alpha)=\sum_{k\ge1}\log(1-e^{-2k\alpha}).
\]
Choose an integer \(V=O((L+1)^2)\), \(V\ge2\), large enough that \(-\log(1-1/V)\le\min_x\alpha_x/2\), using that public lower bound. Draw \(h\ge1\) with probabilities \(w_h=V^{-1}(1-1/V)^{h-1}\), by ordinary geometric trials. All fixed polynomial moments of \(h\) are polynomial in \(L\).

For a uniformly proposed site \(0\le y<A\) choose \(H\asymp L+1\) with \(H\ge e\sup_{x,u} f_{\alpha_x}(u)\). Use the score
\[
 S_x=\log H-c_0(\alpha_x)
 -\frac{2b_h(\alpha_x)}{w_h}\Re\big[(X_h/c)\,e(h(\xi x-y/A))\big].
\]
With \(x=B\) its mean equals \(D_y=\log H-\log f_{\alpha_B}(\theta+\xi B-y/A)\ge1\). Uniformly in the realized \(h,X_h,y\), one has \(|S_x|\le\operatorname{poly}(L)\) and \(|S'_x|\le\operatorname{poly}(L)/n\). Indeed the ratio \(b_h/w_h\) contains the exponential
\[
 e^{-\alpha_x}\exp[-(h-1)(\alpha_x+\log(1-1/V))],
\]
whose rate in \(h-1\) is at least \(\alpha_x/2\). The denominator \(1-e^{-2h\alpha_x}\) is bounded below by a constant times \((L+1)^{-2}\). Its logarithmic derivative and the phase derivative cost only a fixed power of \(h+L\) times \(O(1/n+|\xi|)\) after including \(\alpha'_x\). The same exponential dominates every such power of \(h\). The constant term and its derivative are bounded by summing their exponentially decreasing series.

These are the pointwise guards for the [log-score construction and Gaussian rejection](sampling-a-critical-clock-from-one-blurred-totient-phase.md#sampling-a-positive-gaussian-reference-from-noisy-labels). Explicitly take \(W_0\) polynomial in \(L\) with \(W_0\ge4\sup |S_x|\). To draw a coin of mean \((1+D_y/W_0)/2\), compare one uniform threshold to \((1+S_B/W_0)/2\), holding \(h,X_h,y\) fixed. The partial totient using all dividing primes up to \(X\) is within \(nL/X\) of \(B\). Thus a dyadic stage needs another cutoff with probability at most \(\min(1,\operatorname{poly}(L)/X)\), paying ordinary trial division through the next cutoff. Once all factors are known, finish the same comparison. Computing \(b_h/w_h\) using the combined exponential above avoids division by a very small \(w_h\). Its required argument precision grows only by \(O(\log(2h))\) bits. The logarithmic constant term, rational phases and threshold can be evaluated as in the cited construction. The new cost of drawing \(X_h\) averages to \(\operatorname{poly}(L)\).

The predecessor's inverse-polynomial-gap linear factory gives a \(D_y/W_0\)-coin. Requiring no heads on a Poisson\((W_0)\) number of independent such coins accepts the site with probability \(f_{\alpha_B}(\theta+\xi B-y/A)/H\). This gives the same normalized Gaussian reference on the same \(A\)-grid, with mean site acceptance at least \(1/H\). Its [factor-gated correction to the physical law](sampling-a-critical-clock-from-one-blurred-totient-phase.md#correction-to-the-physical-waiting-time) still applies. The physical-to-reference density ratio differs from one by at most \(n^{-2+o(1)}\) uniformly. On a gate of probability \(2^{-\lfloor L/2\rfloor}\) trial factorization pays for an exact positive residual draw. Thus one obtains the full physical residue with polynomial expected cost. Each output starts fresh score, primitive-coin and proposal tapes.

## Recovering the two coins

Write \(\omega=2\pi/A\), \(z=e^{-i\omega}-1\), and \(G_x=(1+xz)^{-1}\). For a fresh physical residue \(Y=[W]_A\), \(\mathbb E e(Y/A)=G_B^K\). Use the multiplier
\[
               C(x)=\exp(iKx\omega)e(-\xi x)(1+xz)^K .
\]
Then \(\mathbb E[C(B)e(Y/A)]=e(\theta)\), since \(KB/A-\xi B=tB+B/m\). On the full interpolation interval,
\[
 |C(x)|\le\exp(2\pi^2 Kn^2/A^2)<2,\qquad
 \left|\frac{C'(x)}{C(x)}\right|
  =\left|K\left(i\omega+\frac{z}{1+xz}\right)-2\pi i\xi\right|
  \le K(x+1)\omega^2+2\pi|\xi| .
\]
Indeed \(|1+xz|^2=1+4x(x-1)\sin^2(\omega/2)\), and \(|z+i\omega|\le\omega^2/2\), \(|xz^2/(1+xz)|\le x\omega^2\). The derivative is \(O(\operatorname{poly}(L)/n)\). Binary powering of \((1+xz)^K\) stays bounded up to this final exponent, and rational angle reduction and \(O(L)\) guard bits suffice in addition to the requested precision.

Select the real or imaginary component \(F\) of \(C(x)e(Y/A)\) and choose a fixed integer \(J\ge\max(4,2/\kappa)\). Comparing a uniform threshold to \((1+F(B)/J)/2\) by the same partial-totient procedure gives an exact coin of mean \(p=(1+v/J)/2\), where \(v\) is the chosen component of \(e(\theta)\). Apply the affine construction with \(D=\kappa J\) to produce \(q=(1+\kappa v)/2\). Its lower and upper gaps are at least \((1-\kappa)/2\). Each required input coin uses a fresh residue and a fresh threshold. This last amplification allows every fixed \(\kappa<1\) even if an individual corrected score has magnitude greater than one.

There is also a binary reverse interface when the caller may select rotations. Put \(D_*=4A\) and \(s=(q_j-1)/d\). Draw \(H_0,\rho\) independently uniformly on the grid of denominator \(D_*\). Observe the product \(Z=f(W/d+H_0-\rho)f(sW/q_j+H_0)\), where \(f\) equals +1 on \([0,1/2)\) and −1 on the other half of the circle. The signed agreement bit supplies precisely \(Z\). The mean over \(H_0\), given \(W,\rho\), is the grid autocorrelation at \(W/A-\rho\), since \(W/d-sW/q_j=W/A\). Its first grid coefficient is \(|\widehat f(1)|^2=4/[D_*^2\sin^2(\pi/D_*)]\ge4/\pi^2\) by a geometric sum on the first half-grid. Hence \(Ze(\rho)/|\widehat f(1)|^2\), conditional on \(W\) before both rotations, has mean \(e(W/A)\) and uniformly bounded modulus. Substitute this observation for \(e(Y/A)\) above, increasing \(J\) to at least 8. The forward direction returns \(Z\) by evaluating both marks on one full residue. The binary reverse uses all selectable grid rotations, while the full-residue equivalence needs only the two named phase coins. [Half-interval convention and two-clock identity](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#reading-the-two-half-intervals)
