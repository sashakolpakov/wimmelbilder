# Centered geometric waits on a finite translation orbit

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\) and \(\rho=1-1/B\). Take independent positive geometric waits \(G_i\) of mean \(B\). The desired record is \(X=G-gBv\), for a written nonzero integer \(g\) and a written integer vector \(v\) with both positive and negative entries. Fix a positive integer \(q\) and supply \(r=[gB]_q\), where brackets denote least nonnegative residue. In particular \(q=1\) needs no side information. Reverse both \(v,g\), translating the supplied residue accordingly, if necessary to make \(s=\sum_i v_i\ge0\).

Consider the orbit of \(G\) under translations by \(qv\) within the positive integer orthant. It has a first point \(R\) and a finite number \(H\) of points. Given \(R\), the algorithm returns the full conditional \(X\) in expected bit work at most
\[
 \left[1+\min\left\{n^{1/4},
       \sqrt{|g|s}+\sqrt{\frac{|g|n}{qH}}\right\}\right]
             \operatorname{poly}(\text{input bits}).                 \tag{1}
\]
The input includes the orbit representative and the descriptions of the charges. The same bound applies after any event or selection depending only on the orbit, conditional on its retained \(R\). An implementation which first draws its orbit must additionally pay for that draw. This extends the common-direction sampling argument to orbits with two finite endpoints. [One-sign charges](centered-geometric-waits-under-a-common-translation.md)

## The coordinate to sample

From a raw member \(G\), compute \(a=\min_{v_i>0}\lfloor(G_i-1)/(qv_i)\rfloor\) and \(R=G-aqv\). The orbit consists precisely of \(R+qvK\) with
\[
       0\le K<H=1+\min_{v_i<0}\left\lfloor\frac{R_i-1}{q|v_i|}\right\rfloor .
\]
Zero components put no restriction on this interval. The product of the geometric masses along it is proportional to \(\lambda^K\), where \(\lambda=\rho^{qs}\). Any conditioning which depends only on \(R\) leaves these relative masses intact. Write \(b=(gB-r)/q\). It suffices to sample \(Y=K-b\) and return \(R-rv+qvY\). The sampler can also retain \(R\). It discards the old coordinate \(a\) of any raw draw used to generate that orbit.

An integer excess \(D\) with tail \(\Pr(D\ge j)=\rho^j\) comes from the nonnegative difference of two independent centered waits, repeating with fresh waits on a negative difference. Acceptance is at least one half. If \(s>0\), then for any positive binary \(M\), \([\lfloor D/(qs)\rfloor]_M\) has masses proportional to \(\lambda^i\) for \(0\le i<M\). At \(s=0\) use a uniform integer in this range. All these operations have expected polynomial bit work. [Excess law](modular-coincidences-on-a-symmetric-window-of-centered-waits.md#conditioning-on-a-named-or-sampled-residue)

## Paying for the unknown endpoints

Set \(\beta=n/(L+1)\le B\). After finding all prime divisors through an integer cutoff \(D_1\), the partial Euler product bounds \(B\) in a public interval of width at most \(nL/D_1\). Intersect it with \([\beta,n]\). Under the affine map \(z\mapsto(gz-r)/q\), the possible integers \(b\) then lie in a bracket of real width at most \(\delta(D_1)=|g|nL/(qD_1)\). The sign of \(g\) only changes the order of the endpoints. Take the first cutoff to be
\[
 D_0=\max\left(1,\left\lceil
  \frac{|g|nL}{q}\max\left\{\frac1H,\frac{qs}{\beta}\right\}
                       \right\rceil\right).
\]
If this reaches \(\lceil\sqrt n\rceil\), obtain complete verified factors with block products and draw \(K\) directly. Otherwise find the prime divisors through \(D_0\) using block products. Take the least and greatest integers \(b_L,b_U\) in the resulting bracket. Their difference \(w\) satisfies \(0\le w\le H\), and \(qsw\le B\). In particular a bracket of real width less than one determines \(b\) from the supplied residue. The prime searches cost \(O((1+\sqrt{D_1})\operatorname{poly}(L))\) bit operations through \(D_1\le\lceil\sqrt n\rceil\). [Complete small-prime searches and the partial Euler product](unconditional-costs-for-critical-mixed-clock-residues.md#one-threshold-and-complete-small-prime-searches)

Draw \(I\) with masses proportional to \(\lambda^i\) on \(0\le i<H+w\) using the primitive above. Put \(y=I-b_U\), and keep it if
\[
                       -b\le y\le H-1-b.                              \tag{2}
\]
On retention its mass is proportional to \(\lambda^{y+b}\), since the proposal differs by a factor common to the whole accepted interval. For \(\lambda<1\), the acceptance probability is
\[
        \lambda^{b_U-b}\frac{1-\lambda^H}{1-\lambda^{H+w}}
                  \ge \tfrac12 \rho^B\ge\tfrac18 .
\]
Here \(w\le H\), and \((1-1/B)^B\ge1/4\) for \(B\ge2\). At \(\lambda=1\) the acceptance is \(H/(H+w)\ge1/2\).

Test (2) by doubling the prime cutoff until all possible integers \(b\) give the same decision or complete factorization gives the exact one. Within each trial hold \(y\) fixed. At cutoff \(D_1\) an undecided integer bracket must contain at least two integers. The union of possible boundary crossings then contains at most \(2\delta(D_1)\) integer values of \(y\), since each end of (2) moves by the integer bracket width. Each site of the original proposal has mass at most \(1/H+qs/B\). Indeed for \(0<\lambda<1\) its maximum is bounded by
\[
 \frac{1-\lambda}{1-\lambda^H}\le(1-\lambda)+1/H\le qs/B+1/H,
\]
using \(\lambda^H\le e^{-H(1-\lambda)}\). The uniform case satisfies the bound as well. Thus the probability of reaching the next search, averaged over the proposal at the start of the trial, is at most \(\min(1,4D_0/D_1)\). Summing \(\sqrt{D_1}\min(1,4D_0/D_1)\) over dyadic cutoffs \(D_1\ge D_0\) gives \(O(\sqrt{D_0})\). All integer endpoints have polynomial bit length. One may restart with the original bracket after rejection. The constant lower bound on acceptance pays for retries even when a trial's work is correlated with its success. The cap at \(\lceil\sqrt n\rceil\) and the formula for \(D_0\) give (1).

## When the bound is informative

For two opposite charges \(v=(1,-1)\), \(g=q=1\), conditioning on any prescribed total \(S=G_1+G_2\ge2\) gives \(R=(1,S-1)\), \(H=S-1\), \(s=0\). The output is a uniform \(X_1\) on \([1-B,S-1-B]\) and \(X_2=S-X_1\). Even a singleton total costs expected polynomial work when \(S\ge n/\operatorname{poly}(L)\). At \(S=2\) the single possible output gives \(B\) exactly. This example concerns the ordinary positive orthant. Adding a window on \(X_1\) or imposing a noninvariant modular match changes the conditional orbit law. [Fixed totals with a symmetric window and a modular match](parities-of-two-geometric-waits-at-a-fixed-total.md)

When the orbit comes from unrestricted independent waits, put \(s_+=\sum_{v_i>0}v_i\), \(s_-=\sum_{v_i<0}|v_i|\). Then \(H=1+A_++A_-\), where the two minima \(A_\pm=\min_{\pm v_i>0}\lfloor(G_i-1)/(q|v_i|)\rfloor\) are independent with tails \(\rho^{q s_\pm j}\) at \(j\ge0\). For a geometric excess \(A\) with success probability \(p\), \(\mathbb E(1+A)^{-1/2}\le C\sqrt p\). This follows by summing \(p(1-p)^j/\sqrt{1+j}\) and comparing the decreasing tail to the integral of \(e^{-px}/\sqrt x\). Since \(H\ge1+A_\pm\) and \(1-\rho^{q s_\pm}\le q s_\pm/B\), the mean of the last square-root term in (1) is \(O(\sqrt{|g|n\min(s_+,s_-)/B})\). For this average, logarithmic size factors of \(R,H\) may be bounded on \(\max_iG_i\le n^3(h+1)\). The geometric tail beyond that cap pays polynomial moments and the \(n^{1/4}\) cap in (1), where \(h\) is the number of waits. Conditioning can concentrate on short orbits, so the conditional bound uses the actual \(H\). For a supplied \(R\), (1) applies regardless of the probability of obtaining that orbit.
