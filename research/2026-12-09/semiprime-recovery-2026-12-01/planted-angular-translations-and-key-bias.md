# Planting an angular label in a translated interval

Draw the public Fourier pair \((h,k)\) at height \(H\), let \(P\) be prime, and put \(X=k\bmod P\). Fix the interval \(I=\{0,\ldots,w-1\}\) with \(1\le w\le P\), and put \(\theta=w/P\). The following procedure produces a key and one masked pair in polynomial expected bit time. After drawing \((h,k)\), choose independent uniform \(A\in\mathbb F_P^*\) and \(J\in I\), and return
\[
                 (A,C,h,k),\qquad C=J-AX\bmod P .
\]
For the realized key \((A,C)\), the returned pair has exactly its original joint law conditioned on \(C+AX\in I\). The key itself has a calculable bias. On balanced semiprimes at height \(H\asymp\sqrt N\), with \(P\in[N^3,2N^3]\) and \(w/P=\Gamma/H\), the entire output is within \(O(\sqrt{\log^3(2N)/\Gamma})\) in total variation of choosing an independent uniform key and then drawing its masked pair. In particular this error tends to zero when \(\Gamma/\log^3(2N)\to\infty\). [Public joint sampler](joint-angular-and-spatial-fourier-power-sampling.md)

## The key law and its collisions

Write \(f(x)=\Pr(X=x)\), \(\kappa=\sum_x f(x)^2\), and let \(\pi\) be uniform on the \(P(P-1)\) keys. The passing probability at a fixed key is
\[
 D_{A,C}=\sum_x f(x)\mathbf 1_I(C+Ax).
\]
It is positive for the Fourier source. For every integer \(k\), a prime row \(h>2|k|+2\) has positive mass at that label, since \(\operatorname{sinc}(k/h)\ne0\) and the prime Ramanujan sum is either \(-1\) or \(h-1\).

Under planting, the prior joint mass of an original pair and an independent key is multiplied by \(\mathbf1_I(C+AX)/\theta\). Thus the planted key law \(\nu\) has density \(D_{A,C}/\theta\) with respect to \(\pi\), and both key laws use the same conditional pair law. Consequently the total variation and chi-squared divergences between the two **joint one-sample laws** equal those between their key marginals. For any two distinct residues their images under a uniform affine key are uniform ordered distinct residues. The expectation of \(D\) is \(\theta\), and
\[
 \mathbb E_\pi D^2=\kappa\theta+(1-\kappa)\frac{w(w-1)}{P(P-1)},
 \qquad
 \chi^2(\nu\Vert\pi)=\frac{\operatorname{Var}_\pi D}{\theta^2}
 =\frac{1-\theta}{\theta}\frac{P\kappa-1}{P-1}.
 \tag{1}
\]
In particular total variation is at most half the square root of (1).

At fixed \(A\), the center for a planted residue \(x\) is uniform on \(I-Ax\). For residues \(x,y\), the maximal probability of equal centers is \(|I\cap(I+A(x-y))|/w\). A maximal coupling samples their common intersection with this probability and otherwise samples from the two disjoint remainders. The cyclic intervals and their differences are computable in polynomial bit time. For \(x\ne y\), averaging over \(A\) gives \((w-1)/(P-1)\), since each nonzero displacement occurs equally often. For independent original pairs and independently drawn centers sharing the same uniform \(A\), the equality probability is
\[
                  \frac{\kappa}{w}
                +(1-\kappa)\frac{w-1}{w(P-1)}.
 \tag{2}
\]
Here the equality probability at a given displacement is its intersection size divided by \(w^2\).

The planting algorithm chooses its own key. An externally supplied key or a second independent conditional draw at the first key requires a separate sampling procedure. Running it twice with fresh random keys gives two independent outputs with law \(\nu\) on their keys. For the law with an independently specified multiplier and zero-containing endpoint see the [early mask stages](early-angular-mask-stages-at-a-matched-height.md).

## Collision estimate at balanced height

Fix \(N=pq\) with \(p<q<2p\) prime and \(H\asymp\sqrt N\) with fixed comparison constants. For the above range of \(P\),
\[
                  \frac{c}{H}\le\kappa\ll\frac{\log^3(2N)}{H}.
 \tag{3}
\]
Write \(F(k)=\Pr(\text{angular label}=k)\). In the exact power formula the unnormalized mass of \((h,k)\) is
\[
 H^{-2} W(h/H)^2 c_h(N-k)^2\operatorname{sinc}^2(k/h),
\]
with \(W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)}\), \(\operatorname{sinc}(t)=\sin(\pi t)/(\pi t)\) extended at zero, and joint normalization \(\asymp H\). For \(m=|N-k|>0\),
\[
 F(k)\ll H^{-1}\tau(m)\min(1,H^2/k^2)
 \tag{4}
\]
with the minimum set to one at \(k=0\). Indeed group by \(a=(h,m)\), use \(|c_h(m)|\le a\), and extend to all multiples \(h=aj\). For \(b=0,2\) the sums \(v^2\sum_{j\ge1}(vj)^b W(vj)^2\) are bounded uniformly for \(v=a/H>0\). The sum without \(v^2\) is \(O(1/v)\) for \(v\le1\) and decays exponentially for \(v\ge1\). Use the two upper bounds \(1\) and \(h^2/k^2\) for the squared sinc to obtain (4). At \(k=N\), use \(c_h(0)=\varphi(h)\le h\) and the second sinc bound directly. Then \(F(N)\ll H^{-3}N^{-2}\sum_h h^4W(h/H)^2\ll H^2/N^2\). [Exact power and signed-label tail](joint-angular-and-spatial-fourier-power-sampling.md)

Uniformly for every length-\(H\) block of \(k\)'s meeting \([-P/2,P/2]\), the sum of \(\tau(|N-k|)^2\) over its nonzero arguments is \(O(H\log^3(2N))\). To check this, if the least positive argument is below \(H\), all arguments lie below \(2H+1\), with multiplicity at most two. The elementary initial-interval bound follows from \(\tau^2\le\tau_4\) and \(\sum_{m\le Y}\tau_4(m)\le Y(1+\log Y)^3\), by summing over the first three factors. Otherwise bound the sum on one interval \((Y-H,Y]\) with \(H\le Y\le 3N^3\), allowing an endpoint adjustment of one by enlarging the length to \(H+1\). Shiu's theorem for a nonnegative multiplicative function applies to \(g(m)=\tau(m)^2\) with exponent \(1/8\), since \(Y^{1/8}\le H\) for large \(N\). In the formulation of Mangerel's Lemma 3.2, take its upper parameter \(X=Y\). The prime-power bounds \(g(r^e)=(e+1)^2\le4^e\) and \(g(m)\ll_\varepsilon m^\varepsilon\) meet the hypotheses. Since \(g(r)=4\) for primes, its upper bound is \(O(H\prod_{r\le Y}(1+3/r))=O(H\log^3(2Y))\) by Mertens' estimate. All these estimates are uniform in the location of the block. [Shiu, Theorem 1](https://doi.org/10.1515/CRLL.1980.313.161) · [Mangerel, Lemma 3.2](https://doi.org/10.1007/s40687-023-00376-0)

Now partition \(|k|\le P/2\) into positive and negative blocks of length \(H\). On the block at distance \(jH\) from the origin, the squared weight from the minimum in (4) is \(O((1+j)^{-4})\). Including \(k=0\) and the separately bounded \(k=N\) gives \(\sum_{|k|\le P/2}F(k)^2\ll\log^3(2N)/H\). This range injects modulo \(P\). The mass outside is \(O(H/P)\), from the centered sinc-lift bound \(\Pr(|k|>T)\ll H/T\). The squared norm after folding is at most twice the central squared norm plus twice the square of the entire tail mass. This proves the upper bound in (3). The same tail bound gives at least half the probability within \(|k|\le C H\) for an absolute \(C\), proving the lower bound by Cauchy–Schwarz on \(O(H)\) residues. Equations (1) and (3) give the claimed one-sample approximation.

## When the interval must contain the zero residue

An independent uniform translated mask contains zero with probability only \(\theta\). Let \(\pi_0\) be the key law with \(C\) uniform in \(I\) and \(A\) independently uniform in \(\mathbb F_P^*\), so zero always passes. Put \(f_0=f(0)\). For a fixed nonzero residue, the passing probability over these keys is \(\theta'=(w-1)/(P-1)\). Averaged over both the original pair and these keys, the event has probability \(f_0+(1-f_0)\theta'\).

When \(w\ge2\), the nonzero branch of this jointly conditioned law can be sampled directly. Draw an original pair conditioned on \(X\ne0\), and draw a uniformly ordered pair \(J_0,J_1\) of distinct points of \(I\). Set \(C=J_0,\ A=(J_1-J_0)/X\bmod P\). For fixed nonzero \(X\) every passing key arises with equal probability in this prescription. Because \(\theta'\) does not depend on \(X\ne0\), it gives the whole joint law conditional on passing and on \(X\ne0\). At balanced height the initial rejection has bounded expected cost, since \(f_0\asymp1/H\). Indeed the exact zero-label probability is \(\asymp1/H\), and nonzero multiples of \(P\) have total probability \(O(H/P)\). [Zero-label mass and the recovery mask](staged-angular-masks-and-spatial-factor-recovery.md)

The remaining branch draws the original pair conditional on \(X=0\) and an independent key with \(C\in I\). Its required mixture weight in the jointly conditioned law is exactly
\[
              \lambda=\frac{f_0}{f_0+(1-f_0)\theta'}.
 \tag{5}
\]
A sampler returning only the nonzero branch incurs total variation exactly \(\lambda\) against that pooled law. For independent zero-containing keys followed by individually normalized posteriors, any sampler supported on \(X\ne0\) has joint total variation error at least \(\mathbb E_{\pi_0}[f_0/D_{A,C}]\ge\lambda\). This follows by testing the event \(X=0\) and then applying Jensen's inequality. At \(w=1\) every passing label has \(X=0\). At \(\theta=\Gamma/H\) with \(1\le\Gamma\le H\), (5) is \(\asymp1/(1+\Gamma)\) on the balanced inputs. This is also the order of the previously guaranteed factor signal in a narrow zero-containing mask. Planting the nonzero branch supplies no draw on \(X=0\). Under the original unrestricted planting procedure, the marginal of \(h\) is exactly its public prior, whose direct proper-gcd success probability is \(\Theta(1/H)\).
