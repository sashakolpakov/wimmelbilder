# Higher powers of the local frequency weights

This records a bounded test of an attempted amplification, with the primitive numerator conditions retained. It concerns the distribution and gcd readout defined below. It gives neither a factoring lower bound nor a bound for other processing of several samples.

Use the coefficients of [the exact local frequency sampler](exact-local-angular-frequency-power-sampling.md), SHA256 386ffacb35b2b4043a8c3d8ced58f10d528d247d31ab3389fc757761295ea74b:
\[
 H=\lceil\sqrt N\rceil,\quad
 A(x)=(x^{1/2}+x^{3/2})e^{-\pi(x+x^{-1})},\quad
 q_h=e^{-H/(Vh)},
\]
\[
 B_h=(1-q_h)\sum_{\substack{l\ge0\\(l,h)=1}}q_h^l e(Nl/h),
 \qquad |B_h|\le1.
\]
For an integer \(t\ge1\), define
\[
 Z_t=\sum_{h\ge1}A(h/H)^2|B_h|^{2t},\qquad
 \nu_t(h)=A(h/H)^2|B_h|^{2t}/Z_t.
\]
The proposal was to use \(V=\exp(\Theta(Q_N))\) and
\(t\asymp\log H/\log V\), where
\(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\).
If the coprime contribution decayed as \(H/V^t\), this might suppress the background. That decay does not hold.

## Evaluation and the actual sampling cost

At a supplied factored row, the finite formula
\[
 B_h=(1-q_h)\sum_{d\mid h}
          \frac{\mu(d)}{1-q_h^d e(Nd/h)}\quad(h>1)
\]
already evaluates \(B_h\) with the paid divisor and precision costs. The value at \(h=1\) is one. Clip an enclosure for \(|B_h|^2\) to \([0,1]\); the map \(x\mapsto x^t\) is \(t\)-Lipschitz there. Repeated squaring therefore evaluates its power with polynomial work in the requested precision and \(\log t\). Only \(O(\log t)\) additional accuracy bits are needed. There is no enumeration of \(V^t\) tuples at this point.

Retain the factored-shell proposal from the cited sampler: draw \(j\ge0\) with probability \(2^{-j-1}\), then a uniform factored integer \(jH<h\le(j+1)H\). Accept with probability
\[
 \frac{2^j}{4}A(h/H)^2|B_h|^{2t}.
\]
It is at most one because \(A(x)\le2e^{-x}\). The accepted mass at each integer is exactly
\[
 \frac{A(h/H)^2|B_h|^{2t}}{8H}.
\]
Consequently the normalized output is exactly \(\nu_t\), and its expected work is bounded by
\[
 \frac{H}{Z_t}\,
 \operatorname{poly}(\log N,\log t,\operatorname{bits}(V)).
 \tag{1}
\]
This includes the unsuccessful proposals. The earlier mean divisor-count bound applies to the unchanged proposal, and exact real comparisons use geometric refinement tails. The stated cost is an upper bound with an absolute polynomial factor; it does not assert quarter cost for growing \(t\).

For comparison, writing \(S_0=\sum_hA(h/H)^2=\Theta(H)\), Jensen gives
\(Z_t\ge Z_1^t/S_0^{t-1}\). The acquired \(Z_1\gg H/V\) yields only
\(H/Z_t\le C(C'V)^t\). This suffices at fixed \(t\), not at the proposed growing value.

The formal expansion for \(h>1\) is
\[
 |B_h|^{2t}=(1-q_h)^{2t}
 \sum_{\substack{l_1,\ldots,l_t,m_1,\ldots,m_t\ge1\\
                  (h,\prod_i l_i m_i)=1}}
 q_h^{\sum_i(l_i+m_i)}
 e\!\left(\frac{N\sum_i(l_i-m_i)}h\right).
\]
Grouping by the two sums leaves convolution coefficients that depend on \(h\). Pointwise powering is not a compressed interval-sum algorithm across unknown rows.

## A uniform supply of coprime resonant rows

Let \(N=pq\) with odd primes \(p<q<2p\). Fix positive constants \(c_1,c_2,C_t\), and suppose
\[
 e^{c_1Q_N}\le V\le e^{c_2Q_N},\qquad
 1\le t\le C_t\frac{\log H}{\log V}.
 \tag{2}
\]
All assertions below hold for sufficiently large \(N\), uniformly in these ranges. In particular \(V/\log H\to\infty\) and \(V\log\log V=o(H^{1/3})\). The first condition is needed: the earlier sampler's \(H\gg V^8\) guard alone would not imply it.

Put
\[
 L=\lceil8V\log\log V\rceil,\qquad \delta=(6L)^{-1}.
\]
Consider \(H\le h<2H\) for which \(\|N/h\|\le\delta\). Every phase in the defining sum with \(l\le L\) has real part at least \(1/2\). Among the primes in \([V/2,V]\), at most
\(\log(2H)/\log(V/2)\) divide \(h\). The prime number theorem gives at least \(V/(4\log V)\) primes in this interval for large \(V\): subtract its two estimates at \(V\) and \(V/2\). Since eventually \(V\ge16\log(2H)\), at least \(V/(8\log V)\) of these primes do not divide \(h\). These numerators all pass the primitive condition. [Prime number theorem, DLMF 27.2.3](https://dlmf.nist.gov/27.2.E3)

Write \(\alpha=H/h\in(1/2,1]\). For every such numerator \(l\),
\[
 (1-e^{-\alpha/V})e^{-\alpha l/V}\ge\frac1{4eV}.
\]
Their real contribution is at least \(1/(64e\log V)\); the other admitted numerators up to \(L\) contribute nonnegatively. The absolute contribution of the entire remaining tail is at most
\[
 (1-q_h)\sum_{l>L}q_h^l=q_h^{L+1}
 \le e^{-L/(2V)}\le(\log V)^{-4}.
\]
Hence, on every resonant row,
\[
 \Re B_h\ge\frac1{128e\log V}
 \tag{3}
\]
for sufficiently large \(V\). No independence between numerator phases has been used.

There are many such rows for each fixed \(N\). The second derivative of \(kN/x\) on \([H,2H]\) is comparable to \(k/H\), with absolute comparison constants. Thus
\[
 \left|\sum_{H\le h<2H}e(kN/h)\right|
 \ll\sqrt{kH}+\sqrt{H/k}.
\]
This is the second-derivative estimate with exactly those hypotheses, not an equidistribution assumption. [Elkies, statement II and its proof](https://people.math.harvard.edu/~elkies/M259.02/vdc.pdf)

Apply the finite Erdős–Turán discrepancy inequality with \(K=\lfloor H^{1/3}\rfloor\). Its error is at most a constant times
\[
 H/K+\sum_{k\le K}\frac{\sqrt{kH}+\sqrt{H/k}}k
 \ll H/K+\sqrt{HK}+\sqrt H\ll H^{2/3}.
\]
Apply this to the arc of radius \(\delta\) about zero. Consequently
\[
 \#\{H\le h<2H:\|N/h\|\le\delta\}
 =\frac{H}{3L}+O(H^{2/3}).
 \tag{4}
\]
The discrepancy inequality applies to any finite sequence, including this fixed-input sequence. [Montgomery–Vaughan, Theorem 16.3 and proof, pp. 558–559](https://public.websites.umich.edu/hlm/math775/ch16.pdf#page=6)

At most eight integers in this interval share a prime factor with balanced \(N\), for sufficiently large \(N\), since \(H/p\) and \(H/q\) are bounded. Let \(a_*=\min_{1\le x\le2}A(x)^2>0\). Equations (3)–(4) therefore give the actual coprime moment lower bound
\[
 \sum_{\substack{H\le h<2H\\(h,N)=1}}
 A(h/H)^2|B_h|^{2t}
 \ge a_*\left[\frac H{3L}-C_0H^{2/3}-8\right]_+
          \left(\frac1{128e\log V}\right)^{2t}.
 \tag{5}
\]
Here \(C_0\) is an absolute discrepancy constant. The estimate involves all actual primitive gates.

In the range (2), the logarithm of the right side is at least
\[
 \log H-\log V-2t\bigl(\log\log V+O(1)\bigr)
                 -O(\log\log\log V)
 =(1-o(1))\log H.
\]
Thus the coprime background alone is \(H^{1-o(1)}\). At \(t\sim\log H/\log V\), the proposed \(H/V^t=H^{o(1)}\) heuristic has the wrong scale.

## Consequence for this readout

Since \(|B_h|\le1\), the total unnormalized weight of rows with a proper gcd is bounded by
\[
 \sum_{p\mid h}A(h/H)^2+\sum_{q\mid h}A(h/H)^2=O(1).
\]
The constant is uniform on balanced inputs: \(p/H,q/H\) are bounded below, and \(A(x)\le2e^{-x}\) gives convergent geometric sums. Dividing by (5) proves
\[
 \Pr_{h\sim\nu_t}\{1<\gcd(h,N)<N\}
 \le H^{-1+o(1)}=N^{-1/2+o(1)}.
\]
This holds even if a faster acquisition of this particular law is later supplied. It does not bound other readouts, sample combinations, other parameter ranges, angular-mask posteriors, or general factoring algorithms. No factoring/source instances, builds, Git operations, or stopped-task outputs were used.
