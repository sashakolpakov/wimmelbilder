# Sampling a common divisor projection of two Fourier labels

Let \(N\ge3\), \(H\ge1\), and \(d\ge1\) be integers, with the factorization of \(d\) supplied. Run the primitive angular Fourier experiment at input \(dN\) and height \(dH\), writing its spatial and angular labels as \(h',k'\). There is an exact sampler for the joint law conditional on \(d\mid h'\) and \(d\mid k'\). It returns the factorization of \(h'\), uses a bounded expected number of row proposals uniformly in \(d\), and takes expected bit work polynomial in the written input lengths. The conditioning event can itself have probability of order \(1/d\) or smaller.

## Effect of scaling

Write \(W(x)=(x^{-1/2}+x^{1/2})\exp[-\pi(x+1/x)]\), \(A(x)=xW(x)\), and \(\operatorname{sinc}(y)=\sin(\pi y)/(\pi y)\) with value one at zero. At input \(N\) and height \(H\) the unnormalized joint weight and its spatial marginal are
\[
 w_{h,k}=\frac{W(h/H)^2}{H^2}c_h(N-k)^2\operatorname{sinc}^2(k/h),
 \qquad S_h=\sum_k w_{h,k}=A(h/H)^2\frac{\varphi(h)}h .
\]
Here \(h\ge1,\ k\in\mathbb Z\), and the total \(\mathcal T_H=\sum_h S_h\asymp H\) has absolute comparison constants. [Joint law, normalization, and conditional angular sampler](joint-angular-and-spatial-fourier-power-sampling.md)

For every integer \(m\), the Ramanujan sum satisfies \(c_{dh}(dm)=\varphi(dh)c_h(m)/\varphi(h)\). Indeed, in the formula \(c_h(m)=\mu(b)\varphi(h)/\varphi(b)\) with \(b=h/\gcd(h,m)\), common scaling leaves \(b\) fixed. Thus the scaled weight at \(h'=dh,\ k'=dk\) is exactly
\[
 w'_{dh,dk}=\kappa_d(h)^2 w_{h,k},\qquad
 \kappa_d(h)=\frac{\varphi(dh)}{d\varphi(h)}
             =\prod_{\substack{r\mid d\\r\nmid h}}(1-1/r)
\]
with products over primes. In particular the original angular law \(k\mid h\) applies after dividing both retained labels by \(d\). For a spatial row \(h'=dh\) the probability that \(d\mid k'\) is \(\kappa_d(h)\), by dividing the retained row sum by its full scaled marginal.

## Sampling the reweighted row

Extract the constant \((\varphi(d)/d)^2\) from \(\kappa_d(h)^2\). The remaining weight is
\[
 F_d(h)=\prod_{r\mid\gcd(h,d)}(1+g_r)
       =\sum_{\substack{a\mid\operatorname{rad}(d)\\a\mid h}}g(a),
 \qquad g_r=(1-1/r)^{-2}-1,\qquad g(a)=\prod_{r\mid a}g_r .
\]
The normalization \(G=\sum_{a\mid\operatorname{rad}(d)}g(a)/a=\prod_{r\mid d}(1+g_r/r)\) lies between one and an absolute constant, since \(g_r\le6/r\). With \(Z_d=\sum_h S_h F_d(h)\), we have \(Z_d\ge\mathcal T_H\). Using \(A(x)^2\le4e^{-x}\) and \(\sum_{j\ge1}e^{-aj/H}\le H/a\) gives \(Z_d\le4HG\). Consequently the probability of the double projection in the scaled input is exactly \((\varphi(d)/d)^2 Z_d/\mathcal T_{dH}\), of order \((\varphi(d)/d)^2/d\).

1. Choose \(a\mid\operatorname{rad}(d)\) with probability \(g(a)/(aG)\) by including each prime \(r\mid d\) independently with odds \(g_r/r\). This uses rational probabilities and the supplied prime list.
2. Set \(v=a/H\), \(B=\lceil1/v\rceil\). Draw \(t\ge0\) with probabilities \(2^{-t-1}\), then a uniform **factored** integer \(j\) from \(tB<j\le(t+1)B\). Sampling a uniform factored integer up to \((t+1)B\) and rejecting the first \(tB\) values takes \(t+1\) attempts on average. Put \(h=aj\). [Kalai's factored-integer sampler](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)
3. Keep the row with probability \(Bv\,2^{t+1}A(vj)^2\varphi(h)/(32h)\). For \(v\le1\), \(Bv\le2\) and \(vj>t\). For \(v>1\), \(B=1\) and \(vj\ge v+t\). The bound \(A(x)^2\le4e^{-x}\) shows the probability lies in \([0,1]\) in both cases. Restart on rejection.

Multiplying the probabilities gives accepted mass \(g(a)S_h/(32GH)\) for the pair \((a,j)\). Summing its possible representations gives \(F_d(h)S_h/(32GH)\) for \(h\). The acceptance probability \(Z_d/(32GH)\) is bounded below by an absolute positive constant. Given an accepted \(h\), use its merged prime factors to draw \(k\) from the original conditional angular law, then output \(dh,dk\) with the merged factorization of \(dh\).

The exact real acceptance test compares certified approximations with independent uniform bits. To bound its probability within \(2^{-b}\), the rational prefactors require \(O(t+\log(2dH))\) guard bits. Exponentials below the work tolerance can be enclosed by a tail bound. The chance of needing finer than \(b\) bits is \(O(2^{-b})\) conditionally on the proposal. The geometric \(t\) pays the block rejection and output lengths in expectation. Independent restarts charge the mean proposal cost divided by the acceptance probability. The conditional angular draw uses the prime-power residue law and squared-sinc lift from the joint sampler.

## Direct gcd readout

If \(\gcd(d,N)>1\), this public gcd already supplies a proper divisor when it is smaller than \(N\). If \(N\mid d\), the supplied prime list gives the factorization of \(N\). Suppose now \(\gcd(d,N)=1\) and \(N=pq\) for primes \(p<q\). Scaling preserves both label gcds with \(N\). For \(r=p,q\), the identity \(F_d(rj)=F_d(j)\) gives
\[
 \sum_{j\ge1}S_{rj}F_d(rj)
 \le4\sum_{a\mid\operatorname{rad}(d)}\frac{g(a)}{\exp(ra/H)-1}
 \le 4HG/r .
\]
After division by \(Z_d\asymp H\), the probability of a proper spatial gcd is \(O(1/p)\) uniformly in \(d,H\). At \(H\le p<2H\), the row \(h=p\) gives the matching lower bound.

At \(1\le H\le N^2\), the union of the two direct gcd tests has probability at most \(N^{o(1)}/p\). Indeed \(F_d(h)\le(h/\varphi(h))^2\le(1+\log_2 h)^2\), by ordering the distinct prime factors, and \(Z_d\ge\mathcal T_H\). On \(h\le N^4\) apply the original two-label bound with this logarithmic weight. For \(h>N^4\) the exponential row envelope times \((1+\log_2 h)^2\) gives negligible probability. Conversely \(F_d\ge1\) and \(Z_d\ll\mathcal T_H\), so any original event retains at least a fixed fraction of its probability. In particular for balanced odd primes \(p<q<2p\) and \(H=\lceil\sqrt N\rceil\), an angular gcd with coprime spatial label still occurs with probability \(N^{-1/2+o(1)}\). [Original upper bound and angular-only witness](joint-angular-and-spatial-fourier-power-sampling.md)

For \(d>1\), the angular-only divisibility condition \(d\mid k'\) permits additional spatial rows \(d\nmid h'\). The sampler above accounts for the complete mass on the intersection of the two divisibility conditions.
