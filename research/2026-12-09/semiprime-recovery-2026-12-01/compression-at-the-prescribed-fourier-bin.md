# Which compression would lower the running-time exponent?

## A finite compression of the actual conditional means

Use the [padded bin-one experiment](one-balanced-fourier-reading-for-general-inputs.md). Write \(P\) for the hidden period, \(M=PQ\) for the padded length, \(W\) for the aperture and \(\alpha=W/P\in[0.96,0.99]\). Represent \(j\bmod P\) by a centered integer, choosing either representative at a tie. The full-grid posterior is
\[
 \nu(j)=\alpha\left|D_W(j/P-1/W)\right|^2,\qquad
 D_W(u)=W^{-1}\sum_{b=0}^{W-1}e^{2\pi ibu}.
\]
It sums to one. The actual posterior \(\mu\) on the favorable individual mask channel satisfies \(\mu(j)\le 2\nu(j)/a\), where \(a=\nu(1)>0.9548\). This uses the upper bound on the prior mass of every harmonic and the lower bound on its mass at 1. [Original channel bounds](balanced-one-bin-readings-for-all-semiprime-ratios.md)

Let \(K=256\). Write \(d\) for the distance of \(j\) to \(1/\alpha\) on the circle of circumference \(P\). The triangle inequality gives \(d\ge |j|-1/\alpha\). The sine formula for \(D_W\) and \(\sin(\pi d/P)\ge 2d/P\) give \(\nu(j)\le 1/(4\alpha d^2)\) when \(d>0\). There are at most two indices per absolute value. Summing the decreasing tail with an integral gives
\[
 \mu(|j|>K)\le\frac{1}{a\alpha(K-1/\alpha)} .
\]
Conditioning on \(|j|\le K\) changes the expectation of any function with values in \([-1,1]\) by at most twice this bound, which is less than \(0.00856\). **The same 513 harmonic indices suffice for every requested lag**, including lags chosen after the width is fixed. The weights are those of the true posterior. To evaluate its compressed response, one also needs the phases \(\cos(2\pi c_v j/P)\). At \(j=1\) and \(c_v=\operatorname{round}(Mv/B)\), the phase is within \(\pi/P\) of \(\cos(2\pi Qv/B)\). Thus even the first retained coordinate can carry an unknown folded cofactor residue. Truncation alone has no bound on the cost of constructing these quantities from the public observations.

## A modulus-five test with a publicly determined residue class

There is an explicit check on the unpadded prime-period channel at the **original** range of widths. Suppose \(P>20000\) is an odd prime, \(M=N=PQ\), \(5\nmid N\), and the experiment's fixed information determines the folded class \(\{\pm Q\bmod 5\}\). For example, in a semiprime experiment with naming unit \(d=5\) and \((5/N)=-1\), the named period prime has \((5/P)=1\), so \((5/Q)=-1\). Quadratic reciprocity then puts \(Q\) in \(\{\pm2\bmod5\}\). This uses the same name throughout the experiment. For a general supplied naming unit, there is no such assumption. [Prior naming and square-class identities](two-prime-angular-readings-modulo-four.md)

The primitive prior deletes \(j=0\), whose bin-one likelihood vanishes. The posterior is consequently the full \(\nu\). Put \(\lambda=P/W\), \(k=c_v\bmod P\), and let \(g(x)=(1-x)\cos(2\pi x)\) on \([0,1]\). For \(v\ne0\), both \(k,P-k<W\). The two surviving Fejér differences give the exact response \(g(k/W)+g((P-k)/W)\). Put \(r=\|Qv/5\|\), the distance to the nearest integer. The expression differs by less than \(8/P\) from
\[
 F_r(\lambda)=g(\lambda r)+g(\lambda(1-r)).
\]
Indeed, the folded \(k/P\) has rounding error at most \(1/(2P)\) and \(|g'|\le1+2\pi\). Only \(r=1/5,2/5\) occur. Each occurs at two of the five numerators, with zero handled exactly.

| \(r\) | Enclosure for all \(100/99\le\lambda\le25/24\) | Public response mean |
|---|---|---|
| \(1/5\) | \([0.28820,0.30545]\) | \(0.296825\) |
| \(2/5\) | \([-0.80056,-0.77032]\) | \(-0.78544\) |

The rational midpoints hence give grid mean absolute error at most \(0.009498+8/P<0.01\), with no knowledge of the actual \(P/W\). Return 1 at zero. A signed response with a rational mean \(m\) from this table uses an independent Bernoulli draw of probability \((1+m)/2\), of constant expected cost including integer rejection. This gives an actual informative-grid reading where the class is already determined by the setup. Swapping the two possible folded classes swaps the rows at the nonzero numerators. The estimate provides no rule for choosing between them for an arbitrary fixed signal.

For a finite check of the enclosures, \( |F_r''|\le4\pi(r^2+(1-r)^2)+4\pi^2 r(1-r)<17\) on this interval. At its midpoint the derivatives are in \((-0.546,-0.545)\) and \((0.957,0.958)\) respectively. The distance from the midpoint is at most \(25/1584\), so both signs persist and extrema occur at the endpoints. These numerical bounds use finite rational arithmetic. Substitute \(3141592653589793/10^{15}\) for \(\pi\) and the degree-32 Taylor polynomials for sine and cosine. The arguments have absolute value below 6, and the substitution and Taylor errors in each \(F_r,F'_r\) are below \(10^{-10}\). In the order left endpoint, right endpoint, midpoint derivative, the floors of \(10^7\) times the rational approximants are \(3054297,2882317,-5451357\) for \(1/5\) and \(-8005353,-7703466,9577986\) for \(2/5\).

## Accounting for the exponent

A test for a proposed Fourier map uses the two joint powers \(E_+\) and \(E_-\) at one prescribed bin. Its response is \(b=(E_+-E_-)/(E_++E_-)\). Suppose the computed powers are \(sE_\pm(1+e_\pm)\), for a common \(s>0\) that may depend on the bin, and \(|e_\pm|\le\epsilon<1\). Subtraction of the two ratios gives
\[
 |\widehat b-b|\le (1-b^2)\frac{\epsilon}{1-\epsilon}.
\]
The unknown common scale cancels. Multiplicative accuracy on the two already filtered energies is therefore sufficient regardless of the bin's rarity. An additive error allowance measured against the whole signal's energy can exceed both powers. Forming the filtered coordinates from the available implicit source is a separate cost.

Put \(n=\log N\) and \(q=n^{1/4}(\log n)^{3/4}\). For a procedure of cost \(L_{\exp(m)}[1/3,O(1)]\), a sufficient reduced log-size is \(m=O(n^{3/4}(\log n)^{1/4})\). Substitution gives \(m^{1/3}(\log m)^{2/3}=O(q)\). A fixed fractional reduction \(m=cn\) retains exponent \(1/3\). Other procedures have different size thresholds.

For independent trials on one fixed input, let \(C_N\) include formation of the compressed data, computation and verification, including failures. Let \(\pi_N>0\) be the probability that a trial returns a valid result for that input. Expected total work is \(\mathbb E[C_N]/\pi_N\), even when cost and success within a trial are correlated. An exponent drop requires control of this whole ratio.

For instance, in a parity calculation let \(A\) give the full binary constraints on a word and let \(S A\) be a compressed matrix. If their ranks are \(r,r'\), a uniform draw from \(\ker(SA)\) satisfies the original constraints with probability exactly \(2^{-(r-r')}\), by rank-nullity. Hence recovering full relations by uniform rejection incurs this rank loss in the retry cost. A map that is injective on the image of \(A\) can instead remove redundant ambient coordinates with zero loss. This distinction and the Fourier phase example illustrate two different conditions a useful compression must preserve.
