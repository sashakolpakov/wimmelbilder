# False rows and swapped factor pairs in the fixed-temperature beta Gibbs chain

Let \(N\ge101\) be odd and composite. Use the full proper integer box \(2\le x,y<N\) with \(xy\ge N\), or its ordered half \(x\le y\). Fix integers \(E\ge1\) and \(0\le F\le E/3\). The word law \(\pi\) is proportional to \(x^F(N/(xy))^E\). One ideal Gibbs step from a word \(z=(x,y)\) draws \(s\) with density \(k_E(s-\log(y/x))\), then draws a new word with probability proportional to
\[
         x^F(e^{s/2}x+e^{-s/2}y)^{-2E}.
\]
Here \(k_E(u)\) is the probability density proportional to \(\operatorname{sech}^{2E}(u/2)\). The beta identity gives these two conditionals. Their word-to-word transition kernel \(P\) is reversible for \(\pi\), since the old and new words are conditionally independent with the same law given a stationary logit. All time bounds below count complete Gibbs steps, even when the ideal conditionals are supplied. [Beta mixture and its conditional laws](semiprime-recovery-2026-12-01/beta-mixture-of-convex-affine-queries.md)

## A public false starting word

Write \(m=(N+1)/2\) and \(S=\{(x,y):x=2\}\) inside the chosen domain. Every word in \(S\) has \(y\ge m\). The word \((2,m)\) is a legal, explicitly known start in both domains. The entire row has even product, and hence contains no factor pair of \(N\).

Put \(K_E(u)=\operatorname{sech}^{2E}(u/2)\). For \(a,u\ge0\), the hyperbolic cosine addition formula gives \(K_E(a+u)\le K_E(a)K_E(u)\). Symmetry and integration give
\[
 \Pr_{\xi\sim k_E}(\xi\le-a)\le\tfrac12 K_E(a).
\]
In particular a draw from any word in \(S\) satisfies \(s\ge\log(m/2)-1/100\) except with probability at most \(\tfrac12e^{-E/80000}\). Indeed \(\cosh(1/200)\ge1+1/80000\) and \(\log(1+t)\ge t/2\) for \(0\le t\le1\).

On this event put \(t=e^s\ge0.99m/2\). Compare every competing word with \(x\ge3\) to the single reference word \((2,m)\). The denominator ratio satisfies
\[
 \frac{tx+y}{2t+m}\ \ge\ \frac{tx+N/x}{2t+m}
 \ \ge\ r(x):=\frac{0.495x+N/(mx)}{1.99}.
\]
The middle ratio increases with \(t\) since \(mx^2>2N\). The function \(r\) increases for \(x\ge3\) because \(N/m<2\), and \(r(3)>43/40\) for \(N\ge101\), using \(N/m=2N/(N+1)\). Its logarithmic slope satisfies
\[
       \frac{xr'(x)}{r(x)}
        =\frac{0.495x^2-N/m}{0.495x^2+N/m}\ge\frac13
        \qquad(x\ge3).
\]
Consequently \(r(x)\ge(43/40)(x/3)^{1/3}\). For the tilted law the ratio of the competing conditional weight to the reference weight is at most
\[
 (x/2)^F r(x)^{-2E}
 \le (3/2)^F(43/40)^{-2E}(x/3)^{F-2E/3}
 \le e^{-E/128}.
\]
For the last inequality use \(F/E\le1/3\) and \((43/40)^6/(3/2)>128/125\ge e^{3/128}\). At \(F=0\) the simpler bound \((43/40)^{-2E}\) already applies. The reference contributes to the conditional normalizer and there are fewer than \(N^2\) competitors. Hence, writing \(\rho=\sup_{z\in S}P(z,S^c)\),
\[
 \rho\le\tfrac12e^{-E/80000}+
 \begin{cases}
 N^2(43/40)^{-2E},&F=0,\\
 N^2e^{-E/128},&0<F\le E/3 .
 \end{cases}                                                     \tag{1}
\]

For a start anywhere in \(S\), the probability of exiting by step \(j\) is at most \(j\rho\). For the test that accepts a sampled word exactly when its two coordinates multiply to \(N\), the expected time to the first verified pair is at least \(1/\rho\), by the geometric survival bound \(\Pr(\tau_{S^c}>j)\ge(1-\rho)^j\). The same row has stationary probability at most
\[
                       \pi(S)\le N(2/3)^F e^{-E/(2N)} .
\]
In fact \(xy\ge N+1\) there, \(\log(1+1/N)\ge1/(2N)\), and there is a true word of first coordinate at least three in either domain. Thus from \((2,m)\) the total variation distance at step \(j\) is at least \(1-j\rho-\pi(S)\). For \(E\ge160N\,\operatorname{bitlen}(N)\) the row has vanishing target mass, while (1) bounds its exit probability by \(\exp(-\Omega(E))\) as \(N\) grows. The receiver choice \(F=16N,\ E=16N(F+10)\operatorname{bitlen}(N)\) satisfies all these conditions. This start gives a first-hit obstruction at the isolation scale without requiring any knowledge of the factors. [Canonical two-power receivers](two-affine-powers-on-one-convex-hyperbola-cap.md)

## Exact overlap for swapped words

Now take the full box, \(F=0\), and \(N=pq\) for distinct odd primes \(p<q\). The only true words are \(z_+=(p,q)\) and \(z_-=(q,p)\). Swapping coordinates and reflecting the logit leaves the joint law invariant. Write \(a=\log(q/p)>0\). Their conditional logit densities are \(k_+(s)=k_E(s-a)\) and \(k_-(s)=k_E(s+a)\). Symmetry and strict unimodality locate their crossing at zero. Their exact overlap, invariant under a common bijective measurable coordinate change with measurable inverse, is
\[
 \mathcal O=\int_{\mathbb R}\min(k_+,k_-)\,ds
       =2\Pr_{\xi\sim k_E}(\xi\le-a)
       =2 I_{p/(p+q)}(E,E)
       \le\left(\frac{4pq}{(p+q)^2}\right)^E .                  \tag{2}
\]
Here \(I_t(E,E)\) is the regularized incomplete beta function. Under \(k_E\), \(e^\xi/(1+e^\xi)\) has the \(\operatorname{Beta}(E,E)\) law by substitution. For integer \(E\), \(I_t(E,E)\) is also \(\Pr(\operatorname{Bin}(2E-1,t)\ge E)\), as seen by differentiating the binomial tail and matching its value at zero. The upper bound follows from the one-sided kernel estimate above and \(\operatorname{sech}^2(a/2)=4pq/(p+q)^2\). These are identities or bounds on overlap and do not require summing a numerical list of \(2E-1\) terms.

Let \(\pi_*=\pi(z_+)=\pi(z_-)\), let \(Q(s)\) be the stationary logit density, and let \(D_f\) denote all false words. Bayes' formula and \(Q(s)\ge\pi_*[k_+(s)+k_-(s)]\) give
\[
 P(z_+,z_-)=\int k_+(s)\frac{\pi_* k_-(s)}{Q(s)}\,ds
 \le\int\frac{k_+(s)k_-(s)}{k_+(s)+k_-(s)}\,ds\le\mathcal O .
\]
Reversibility gives \(\pi_*P(z_+,D_f)\le\pi(D_f)\). The two true weights are each one in normalized product units, and each false weight is at most \(e^{-E/(2N)}\). It follows that
\[
 1-P(z_+,z_+)\le\mathcal O+N^2e^{-E/(2N)},\qquad
 \pi_*^{-1}\le 2+N^2e^{-E/(2N)} .
\]
The same bounds hold from \(z_-\). For example \(q/p\ge6/5\) gives \(\mathcal O\le(120/121)^E\). From one true word the probability of remaining there for the first \(j\) steps is at least \(1-j(\mathcal O+N^2e^{-E/(2N)})\). Its distance to stationarity is at least this quantity minus \(\pi_*\). At the isolation scale the point start has density bounded by \(2+o(1)\) relative to \(\pi\), so it is a constant-warm example of slow orientation mixing when the displayed exit bound is small.

Initializing at either swapped word already supplies a factor. Its mixing bound concerns the full word distribution. The public false-row start bounds the waiting time for a sampled word whose product equals \(N\), and it is cold when its stationary mass is small. Other arithmetic tests on the sampled coordinates would require a separate analysis. Both conclusions concern the specified fixed-temperature conditional updates.
