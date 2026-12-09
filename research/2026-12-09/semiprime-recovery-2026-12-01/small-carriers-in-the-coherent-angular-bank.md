# Exact angular sampling at small integer carriers

Let \(N=pq\) with odd primes \(p\le q\), possibly equal, and put \(H=\lfloor\sqrt N\rfloor\). The factors are hidden. For any public integer carrier \(d\), let \(b\) be a signed representative of \(d\bmod N\). The centered representative minimizes the bound below. If a lower bound \(1\le P\le p\) is known, the complete integer angular law of the finite bank at **the original carrier \(d\)** can be sampled exactly in expected bit work
\[
 \operatorname{poly}(n)\bigl(1+\min\{H,|b|,b^2/P\}\bigr),
 \qquad n=\operatorname{bitlength}(2N)+\operatorname{bitlength}(2+|d|)+\operatorname{bitlength}(2+|b|).
\]
One may always use \(P=1\). On balanced semiprimes \(q\le2p\), this gives polynomial expected bit work for \(|b|\le\sqrt H\). At those carriers the probability of obtaining a proper factor from \(\gcd(d-k,N)\) is \(O((1+\log H)^2/p)\). [All-ratio bank and its zero-carrier sampler](an-angular-factor-label-for-all-factor-ratios.md)

## Row masses

Write \(e(x)=\exp(2\pi i x)\), \(D_H(x)=H^{-1}\sum_{v=1}^H e(vx)\) and \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\), with value one at zero. For \(2\le h\le H\) define
\[
 Q_h(r)=\sum_{a\bmod h,\,(a,h)=1}D_H(Na/h)e(-ra/h).
\]
The unnormalized mass of the pair \((h,k)\) is
\[
 \frac{|Q_h(k-d)|^2}{h(h-1)}\operatorname{sinc}^2(k/h),\qquad k\in\mathbb Z.
\]
On each residue class modulo \(h\), the sinc squares sum to one. The unique divisor row \(h=p\) has mass one. Its dominant residue \(b\bmod p\) has mass \(1-1/p\), and its remaining mass \(1/p\) is uniform on the other residues. This follows by summing the additive character on the nonzero classes modulo \(p\). The mass of the single **integer** \(b\) on this row is therefore \(1-\delta_p\), where
\[
 \delta_p=1-(1-1/p)\operatorname{sinc}^2(b/p),\qquad
 \frac1p\le\delta_p\le\min\{1,1/p+4b^2/p^2\}.
\]
Indeed, \(\operatorname{sinc}^2 x\) is the mean of \(\cos(2\pi x(U-V))\) for independent uniforms on \([-1/2,1/2]\). The quadratic upper bound for \(1-\cos\) gives \(1-\operatorname{sinc}^2x\le\pi^2 x^2/3\).

## Sampling the hidden divisor row

Partition \([2,H]\cap\mathbb Z\) into shells \(I=(A,2A]\cap[2,H]\) for powers of two \(A\ge1\). Omit shells lying entirely below \(P\). In every remaining shell of size \(K\), draw a uniform subset of the following deterministic size and test each selected integer for divisibility into \(N\). The subset size is
\[
 m_I=\min\{K,\lceil K/A+4Kb^2/A^2\rceil\}.
\]
In the shell containing \(p\), its inclusion probability \(\pi_I=m_I/K>0\) satisfies \(\pi_I\ge\delta_p\). If \(p\) is found, activate an independent coin of probability \(\delta_p/\pi_I\). On activation generate the divisor-row law conditioned on \(k\ne b\). In every other case return \(b\). The unconditional activation probability is exactly \(\delta_p\).

On activation, use the minor-residue branch with probability \(1/(p\delta_p)\). Choose a uniform residue different from \(b\bmod p\) and give it its ordinary squared-sinc lift. Otherwise set \(x=b/p\) and use the dominant residue conditioned on \(k\ne b\). If \(x=0\) this latter branch has probability zero. If \(x\) is a nonzero integer its answer is \(k=0\). For a noninteger \(|x|>1/2\), repeat the ordinary lift of the residue until the answer differs from \(b\). Its acceptance probability is at least \(1-4/\pi^2\). For \(0<|x|\le1/2\), write \(k=b+jp\) and sample \(j\ne0\) with weights \((j+x)^{-2}\). An explicit proposal chooses \(l\ge0\) with probability \(2^{-l-1}\), \(|j|\) uniformly in \([2^l,2^{l+1})\), and a fair sign. Each weight is at most 16 times its proposal probability, and summing the two weights for \(j=\pm1\) gives acceptance at least \(1/18\). This last test uses rational arithmetic and has bounded expected polynomial bit cost even as \(x\to0\). [Ordinary exact squared-sinc lift](joint-angular-and-spatial-fourier-power-sampling.md)

All real coins above use a fresh uniform binary expansion and certified absolute approximations until the comparison is determined. Integer cases are recognizable exactly. To obtain \(t\) bits of absolute coin precision requires \(\operatorname{poly}(n+t)\) bit work by range reduction and the sine series, since \(\pi_I,\delta_p\ge1/H\). Comparing to a uniform random number requires more than \(t\) bits with probability \(O(2^{-t})\), including when the coin equals one. For each subset, a partial Fisher–Yates shuffle with a dictionary for touched positions costs \(m_I\operatorname{poly}(n)\) expected bit operations. Equivalently, order \(K\) positions by independent random priorities. One can avoid random-access memory when \(m_I\le K/2\) by drawing batches of \(4m_I\) independent positions, sorting to test for at least \(m_I\) distinct entries, and taking the first \(m_I\) distinct entries in draw order. The expected draws to reach that count are at most \(2m_I\), so each batch succeeds with probability at least one half. For \(m_I>K/2\), sorting all \(K\) positions by independent random bit strings costs \(m_I\operatorname{poly}(n)\) expected bit work. These methods enumerate a whole shell only when its size is charged. As \(K\le A\), the sum of the subset sizes is \(O(\log(2H)+|b|)\) by splitting at \(A=|b|\). It is also \(O(\log(2H)+b^2/P)\) since surviving shells have \(A\ge P/2\), and it never exceeds \(H\).

## Completing the angular marginal

Put \(K_0=H-1\), \(E=2(1+\lceil\log_2(2H)\rceil)^2\). On each fresh trial use the divisor-row sampler with probability \(1/(1+E)\) and accept its output. Otherwise draw a uniform factored \(h\in[2,H]\) and a uniform \(r\bmod h\). Restart if \(h\mid N\). Otherwise accept with probability
\[
 \frac{K_0 |Q_h(r-d)|^2}{E(h-1)}.
\]
On acceptance, return the ordinary squared-sinc lift of \(r\bmod h\). For \(h\nmid N\), writing \(g=(h,N)\), \(s=h/g>1\), each nonzero phase \(a'/s\) occurs at most \(g\) times. Summing \(|D_H(a'/s)|\le s/(2H\min(a',s-a'))\) gives \(|Q_h|\le(h/H)(1+\log h)\), uniformly in its argument. This makes the proposed coin at most one. Its numerator is rational since
\[
 Q_h(w)=H^{-1}\sum_{a\mid h}a\mu(h/a)\#\{1\le v\le H:Nv\equiv w\pmod a\}.
\]
Each count is one progression or zero, with the gcd of \(N,a\) tested first. A uniform factored integer in this interval and the divisor sum have polynomial expected bit cost. The mean divisor count is \(O(1+\log H)\). [Uniform factored integers](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

Each row contributes its correct mass divided by \(1+E\) per trial. Trial success is at least \(1/(1+E)\). The expected total cost is the mean cost of a fresh trial divided by its success probability, allowing dependence between cost and success within a trial. This proves the claimed joint work bound. Replacing \(d\) by \(b\) only in the divisor-row construction is legitimate because \(p\mid N\). Every nondivisor coin still uses \(r-d\). There is no integer translation of the output. A public random carrier sampled before the trial loop has the exact joint law with its conditional label by this construction. Its cost is its own generation cost plus the average of the fixed-carrier bounds.

Finally, \(\gcd(d-k,N)=\gcd(b-k,N)\). On the divisor row only the exceptional mass \(\delta_p\) can help. More precisely, in its dominant residue \(k=b+jp\) the gcd is proper exactly for \(q\nmid j\), including when \(p=q\). For \(0<|b|\le p/2\) this conditional useful mass is \(\Theta(b^2/p^2)\). The upper bound follows from \(1-\operatorname{sinc}^2(b/p)\le4b^2/p^2\), and \(j=1\) alone gives the lower bound since \(|\sin(\pi b/p)|\ge2|b|/p\). For \(|b|\le p/2\), on a nondivisor row the mass of each label \(k\) is at most \(C(1+\log H)^2 H^{-2}\min(1,h^2/k^2)\), with the minimum taken as one at zero. Proper gcd implies \(k=b+ja\) for \(a=p\) or \(q\) and \(j\ne0\). On these progressions \(|k|\ge |j|a/2\), so the sum of the minimum is \(O(h/a)\) by summing inverse squares beyond \(|j|\asymp h/a\). Summing over \(h\le H\) and using total mass at least one bounds success by \(\delta_p+O((1+\log H)^2/p)\). In the balanced range \(p\ge H/\sqrt2\), \(|b|\le\sqrt H\) gives \(\delta_p=O(1/p)\) and \(|b|\le p/2\) for all sufficiently large \(H\). An absolute constant covers the finite smaller range.
