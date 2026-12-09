# Random angular divisibility and recovery of the zero-label law

Let \(N\ge3\) and \(H\ge1\) be integers. Draw a modulus \(D\) uniformly from the integers in \([X,2X)\), independently of the Fourier pair \((h,k)\), where \(X\ge H\) is an integer. Write \(E_D=\{k:D\mid k\}\), put \(z=\Pr(k=0)\), and define
\[
               u_D=\Pr(k\ne0,\ D\mid k).
\]
There are absolute constants such that, for every fixed \(N,H,X\),
\[
                    \mathbb E_D u_D\asymp H/X^2.                 \tag{1}
\]
For any composite \(N\), at the dyadic height \(H\le p<2H\) of its least prime factor, the exact joint law conditional on \(D\mid k\) has average total variation distance \(O((H/X)^2)\) from the law conditional on \(k=0\). The same upper bound holds for the spatial marginal. Already \(X=H\) gives a constant lower bound on the averaged probability of a proper spatial gcd. Taking \(X=\lceil H\sqrt{\log(2N)}\rceil\) gives joint error \(O(1/\log(2N))\). The modulus is public and needs no factorization. Ordinary rejection takes \(\Theta(H)\) draws on balanced semiprimes.

## Upper bound on nonzero multiples

Write \(W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)}\), \(A_h=(h/H)W(h/H)\), and \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\), extended at zero. For the publicly samplable joint Fourier law, the row marginal and angular conditional are
\[
 \Pr(h)=\frac{A_h^2}{\mathcal T}\frac{\varphi(h)}h,\qquad
 \Pr(k\mid h)=\frac{c_h(N-k)^2}{h\varphi(h)}
                         \operatorname{sinc}^2(k/h),\qquad
 \mathcal T\asymp H .
\]
Here \(c_h(y)=\sum_{a\bmod h,\,(a,h)=1}\exp(2\pi iay/h)\) is real. Additive orthogonality gives \(\sum_{y\bmod h} c_h(y)^2=h\varphi(h)\), including \(h=1\). [Joint law and exact classical sampler](joint-angular-and-spatial-fourier-power-sampling.md)

Fix \(h\ge1\) and \(t\ne0\). On a complete period in \(D\bmod h\), each residue of \(N-Dt\) has at most \((t,h)\) preimages. In any interval of \(X\) consecutive integers, each residue of \(D\bmod h\) occurs at most \(X/h+1\) times. Positivity gives
\[
    \mathbb E_D c_h(N-Dt)^2
            \le (1+h/X)(t,h)\varphi(h).
\]
Using \(D\ge X\) in the sinc denominator, we obtain
\[
 \mathbb E_D\sum_{t\ne0}\Pr(k=Dt\mid h)
   \le \frac{(1+h/X)h}{\pi^2 X^2}
           \sum_{t\ne0}\frac{(t,h)}{t^2}
   = \frac{2\zeta(2)(1+h/X)h}{\pi^2X^2}
           \sum_{d\mid h}\frac{\varphi(d)}{d^2}.
\]
The equality follows by expanding \((t,h)=\sum_{d\mid(t,h)}\varphi(d)\) and interchanging nonnegative sums. At each prime power the row marginal absorbs the divisor sum, since
\[
 \frac{\varphi(h)}h\sum_{d\mid h}\frac{\varphi(d)}{d^2}
 =\prod_{r^a\parallel h}\left(1-\frac1r\right)
                   \left(1+\frac{1-r^{-a}}r\right)\le1 .
\]
Now sum over rows and use \(\sum_h h^j A_h^2\ll_j H^{j+1}\) for \(j=1,2\), from exponential decay on blocks of length \(H\). This gives \(\mathbb E_D u_D\ll H(1+H/X)/X^2\), proving the upper bound in (1).

## Matching alias mass from even rows

For even \(h\), every reduced numerator is odd, so \(c_h(y+h/2)=-c_h(y)\). Pairing the two arguments a half-period apart gives the identity
\[
 \frac1h\sum_{d\bmod h} c_h(N-d)^2\sin^2(\pi d/h)
                         =\frac{\varphi(h)}2.
\]
For \(h\le X\) the interval \([X,2X)\) contains \(\lfloor X/h\rfloor\ge X/(2h)\) disjoint complete periods. Keep only the label \(k=D\), a nonzero multiple of the chosen modulus. The period identity and \(D<2X\) give
\[
 \mathbb E_D\Pr(k=D\mid h)
 =\mathbb E_D \frac{h\,c_h(N-D)^2\sin^2(\pi D/h)}
                         {\varphi(h)\pi^2D^2}
 \ \ge\ \frac{h}{16\pi^2 X^2}
 \qquad (h\text{ even},\ h\le X).
\]
Even rows in \([H/2,H]\) carry a constant fraction of the row probability for \(H\ge2\). Indeed \(A_h^2\) is bounded below on this scaled interval, \(\varphi(2b)/(2b)\ge\varphi(b)/(2b)\), and \(\sum_{H/4\le b\le H/2}\varphi(b)/b\gg H\) for large \(H\). The last estimate follows from \(\varphi(b)/b=\sum_{d\mid b}\mu(d)/d\), with mean \(1/\zeta(2)\) and summatory error \(O(\log(2H))\). Every remaining integer \(H\ge2\) has an even row in the interval, and the row law is independent of \(N\). This proves the lower bound in (1) for \(H\ge2\). At \(H=1\) use the positive row \(h=2\) if \(X\ge2\). For \(H=X=1\), \(D=1\) and the same row has conditional probability \(2/\pi^2\) at \(k=1\), for every \(N\).

## Conditional error and proper-factor probability

Now take \(N\) composite and \(H\le p<2H\) matched as above. Write \(G=\{1<(h,N)<N\}\) and \(g=\Pr(G,k=0)\). The pair \((p,0)\) alone has probability \(\gg1/H\) because \(c_p(N)=p-1\) and \(p/H\in[1,2)\). At zero, the improper gcds come from coprime rows and multiples of \(N\). Before dividing by \(\mathcal T\), coprime rows contribute \(O(1/H)\) by \(|c_h(N)|\le1\). Multiples of \(N\) contribute \(O(e^{-cN/H})\) using \(|c_h(N)|\le N\) and exponential decay of \(W(h/H)^2\). Since \(N/H\ge H\), this gives \(z-g=O(H^{-2})\). In particular \(g\gg1/H\), \(z\ge g\), and \(g/z\gg1\) even at bounded matched heights. These estimates also hold for prime powers. [Matched-height zero slice and proper gcds](staged-angular-masks-and-spatial-factor-recovery.md)

For each fixed \(D\), the joint law conditional on \(D\mid k\) is a mixture with weight \(z/(z+u_D)\) on the exact zero slice and the remaining weight on disjoint nonzero labels. Thus its joint total variation distance from the zero-slice law is exactly \(u_D/(z+u_D)\). Projection to the spatial row can only decrease the distance. Averaging over the independently chosen \(D\) gives
\[
 \mathbb E_D\,\frac{u_D}{z+u_D}\le\frac{\mathbb E_D u_D}{z}
                                  \ll (H/X)^2 .
\]
Equation (1) gives a matching order for the **unnormalized nonzero alias probability**. A matching lower bound for the average normalized distance would require additional control of its denominator. For proper factors,
\[
 \mathbb E_D\Pr(G\mid E_D)
 \ \ge\ \mathbb E_D\frac{g}{z+u_D}
 \ \ge\ \frac{g}{z+\mathbb E_D u_D}\gg1 \qquad(X\ge H).
\]
The middle inequality is Jensen's inequality applied to the positive denominators. More quantitatively, the conditional proper-gcd success averaged over \(D\) is at least \(1-O(1/H+(H/X)^2)\), by the zero-slice success and the total variation estimate. All averages here choose \(D\) first and use its separately normalized posterior.

## Sampling cost and the reduction

Given a factored row \(h\), the existing congruence procedure computes \(\Pr(E_D\mid h)\) to requested absolute precision and draws \(k\) exactly conditional on divisibility when the event has positive mass. It accepts composite moduli and common prime powers with \(h\). The needed global spatial law instead has weights \(\Pr(h)\Pr(E_D\mid h)\) normalized across the rows. [Supplied-row congruence computation and sampler](angular-congruence-conditioned-on-a-factored-row.md)

Ordinary rejection obtains the exact global conditional law. Draw \(D\) once and keep it fixed while generating independent original pairs until \(D\mid k\). At every fixed \(D\) the expected number of proposals is \(1/(z+u_D)\). Its average satisfies the exact identity
\[
        z\,\mathbb E_D\frac1{z+u_D}
               =1-\mathbb E_D\frac{u_D}{z+u_D}.
\]
Jensen’s inequality also places the mean proposal count between \(1/(z+\mathbb E_D u_D)\) and \(1/z\). For balanced semiprimes \(N=pq,\ p<q<2p\), the four gcd classes yield \(z=\Theta(1/H)\), and ordinary rejection takes \(\Theta(H)\) draws on average for every \(X\ge H\). The modular test is polynomial in the written lengths. At fixed \(D\), a proposal's cost may correlate with its success but is independent of earlier failures, so expected total bit work is its mean work divided by \(z+u_D\). [Balanced zero-mode estimate](joint-angular-and-spatial-fourier-power-sampling.md)

A faster spatial sampler with expected quarter-exponent cost at the matched height and average total variation error smaller than half the constant success guarantee would suffice for classical \(L_N[1/4,O(1)]\) factoring. One may use \(X=H\), test all dyadic heights up to \(\sqrt N\), and verify each proposed gcd. Cap each trial at a sufficiently large constant multiple of the certified matched-height mean. Markov's inequality charges a constant fraction of the matched success probability even when cost and success correlate. Use fresh moduli and sampler randomness on every pass through the heights for each current input, test primality and recurse on proper verified splits. There are \(O(\log(2N))\) splits. The outstanding step is to generate the global spatial draw at quarter-exponent cost.
