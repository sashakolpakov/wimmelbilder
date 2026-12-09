# An angular factor label for every odd composite

Let \(N\ge9\) be odd and composite, \(H=\lfloor\sqrt N\rfloor\). There is a public Fourier law on a single integer label \(k\) such that
\[
                 \Pr\{1<\gcd(H-k,N)<N\}>1/8 .
\]
The same choice of parameters works for every factor ratio and for repeated prime factors. This is a statement about the normalized angular power of the signal below. Sampling that power efficiently is open. With the cell phase set to zero, its angular power on **every semiprime** does have an exact polynomial-expected-bit-time sampler. This distinction persists even though the two signals have exactly the same power at each spatial row after summing over the angular labels.

## A finite bank with a public phase

Write \(e(x)=\exp(2\pi ix)\), \(D_H(x)=H^{-1}\sum_{b=1}^He(bx)\), and \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\), with value one at zero. For \(0\le u,z<1\), set
\[
 P_d(u,z)=\sum_{h=2}^H\sqrt{\frac h{h-1}}\,
 e(hz)\,\mathbf1_{(n_h,h)=1}\,D_H(Nn_h/h)\,e(d n_h/h),
 \qquad n_h=\lfloor hu\rfloor .
\]
This averages the phases for numerators \(bN+d\) coherently inside each angular cell. The factor \(h/(h-1)\) in power is public. The spatial window and amplitude are specified here for all \(N\); the previous balanced construction used a shorter window that was known to contain only one noncoprime row. [Balanced finite bank](coherent-multiple-bank-and-its-angular-marginal.md) · [Fourier coefficients of the angular cells](joint-angular-and-spatial-fourier-power-sampling.md)

Define \(Q_h(r)=\sum_{a\bmod h,\,(a,h)=1}D_H(Na/h)e(-ra/h)\). For fixed \(h\), the unnormalized power in the residue \(r=k\bmod h\) is
\[
 L_d(h,r)=\frac{|Q_h(r-d)|^2}{h(h-1)} .
\]
Within that residue, the probability of an integer \(k\) is \(\operatorname{sinc}^2(k/h)\). These weights sum to one by Parseval for a single angular cell. The total power \(M_h\) at row \(h\) is
\[
 M_h=\frac{1}{h-1}\sum_{a\bmod h,\,(a,h)=1}|D_H(Na/h)|^2 ,
\]
independent of \(d\). The angular law in the claim sums over \(h\) and normalizes by \(\sum_{h=2}^H M_h\).

If \(h\mid N\), then \(Q_h(r)=c_h(r)\), the Ramanujan sum, and \(M_h=\varphi(h)/(h-1)\). At least one such row is prime, so the divisor rows have total mass at least one. For \(h\nmid N\), let \(g=(h,N)\) and \(s=h/g>1\). Each unit phase \(a'/s\) occurs at most \(g\) times in \(Na/h\bmod1\). Geometric summation gives \(|D_H(a'/s)|\le s/[2H\min(a',s-a')]\) for the representatives \(0<a'<s\). Therefore
\[
 M_h\le\frac{\zeta(2)g s^2}{2H^2(h-1)}
     \le\frac{\zeta(2)h}{H^2},\qquad
 \sum_{\substack{2\le h\le H\\h\nmid N}}M_h
     \le\frac{2\zeta(2)}3 .
\]
The last inequality uses \(H\ge3\). This count includes rows sharing only part of a divisor with \(N\).

## The shifted angular label

Choose \(d=H\). Conditional on a divisor row \(h\), the residue law is \(c_h(r-H)^2/[h\varphi(h)]\). There are \(\varphi(h)\) residues with \((H-r,h)=1\) and \(c_h(r-H)=\mu(h)\) at all of them. Their combined probability is exactly \(\mu(h)^2/h\). In every other residue the centered integer representative \(k\) satisfies \((H-k,h)>1\), and its conditional probability is at least \(4/\pi^2\) by the sinc formula. Also \(0<H-k\le3H/2<N\). Thus its gcd with \(N\) is proper. Every divisor row is odd and \(h\ge3\), so its conditional success probability is at least \(8/(3\pi^2)\). The bound on the other rows proves
\[
 \Pr\{1<\gcd(H-k,N)<N\}
 \ \ge\ \frac{8}{3\pi^2(1+2\zeta(2)/3)}\ >\ \frac18 .
\]
For \(N=pq\) with \(p\le q\) prime, the only divisor row is \(p\). Its dominant residue is \(H\bmod p\), and this one row suffices for the bound at every factor ratio.

Any classical sampler within total variation \(1/16\) of this shifted angular law on each odd composite would give a proper factor with probability at least \(1/16\) per draw. Verified splitting and primality testing give a complete expected-time reduction. Even inputs can be divided by two directly. With expected sampling cost \(L_N[1/4,O(1)]\) uniformly in the input, independent retries and recursion preserve this bound, since the binary splitting tree has \(O(\log N)\) nodes and each node size is at most \(N\).

## Exact measurement with zero cell phase on semiprimes

Now let \(N=pq,\ p\le q,\ d=0\). The divisor row \(p\) has mass one. Its integer angular label is zero with probability \(1-1/p\). Otherwise its residue is uniform on \(1,\ldots,p-1\) and it uses the squared-sinc lift. The following two proposals generate the exact angular law in expected work polynomial in \(\log N\). Put \(K=H-1\) and \(E=2(1+\lceil\log_2(2H)\rceil)^2\). Choose the first proposal with probability \(1/(1+E)\), and the second otherwise.

1. Split \([2,H]\cap\mathbb Z\) into shells \((2^{j-1},2^j]\cap[2,H]\). Draw one uniform integer \(v\) from each nonempty shell. Test \(v\mid N\). Only \(p\) can pass. If it passes, retain it with probability \(K_j/v\), where \(K_j\) is the size of its shell. Return the lifted uniform nonzero residue on retention; in all other cases return zero. Since \(K_j\le p\) in the unique shell containing \(p\), the chance of retention is exactly \(1/p\). This proposal always returns a label.

2. Draw \(h\) uniformly from \(2,\ldots,H\) with its factorization and draw \(r\) uniformly modulo \(h\). Restart the trial if \(h\mid N\). For every other \(h\), accept with probability \(K|Q_h(r)|^2/[E(h-1)]\). On acceptance return the squared-sinc lift of \(r\) at \(h\), and otherwise restart.

For the second proposal, the phase multiplicity bound above gives \(|Q_h(r)|\le(h/H)(1+\log h)\). This makes the proposed coin at most one for every \(h\nmid N\). Its accepted unnormalized weight is exactly \(L_0(h,r)/(1+E)\) per trial. The coin uses rational arithmetic through
\[
 Q_h(r)=\frac1H\sum_{a\mid h}a\mu(h/a)\,
              \#\{1\le b\le H:Nb\equiv r\bmod a\}.
\]
Writing \(v=(N,a)\), the count is zero unless \(v\mid r\), and otherwise counts one progression modulo \(a/v\). This includes the modulus-one case. Thus partial gcds cause no missing rows. The mean number of divisors to enumerate is \(O(1+\log H)\) for uniform \(h\), by counting multiples. Uniform factored proposals, unbiased rational coins and the exact squared-sinc lift all have polynomial expected bit cost. The two proposals together accept with probability at least \(1/(1+E)\); this pays for all failed draws. [Kalai's factored sampler](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf) · [Exact squared-sinc lift](joint-angular-and-spatial-fourier-power-sampling.md)

Changing \(d\) permutes the residue weights at each \(h\) but leaves the sinc weights on the integers fixed. Translating a sampled unshifted integer label would also translate its sinc weight. In particular, on the \(p\) row the frequent unshifted label is \(0\); the useful shifted label is the centered representative of \(H\bmod p\). The proof of the shifted success probability supplies neither that representative nor a sampler for the shifted marginal.

One can locate this difference in the actual sampling procedure. For \(d=H\), the second proposal works unchanged with \(Q_h(r-H)\). On the first proposal's rare retention, add \(H\bmod p\) to its uniform nonzero residue before lifting. The sole unfinished case is the first proposal's other outcome. It now requires lifting the residue \(H\bmod p\) to an integer with the squared-sinc weights for the hidden row \(p\).

There is also a quantitative test of a simple translation. Let \(X\) have the exact unshifted angular law on \(N=pq\). Reporting \(k=H+X\) succeeds in the shifted gcd test only when \(1<\gcd(X,N)<N\). The unnormalized contribution of the divisor row to this event is at most \(1/p\), because all its outcomes except mass \(1/p\) have \(X=0\). For a nondivisor row the bound for \(Q_h\) shows that its mass at each nonzero integer \(x\) is at most
\[
 C(1+\log H)^2 H^{-2}\min(1,h^2/x^2).
\]
For \(a=p,q\), summing the last minimum over all nonzero multiples of \(a\) costs \(O(h/a)\): split at the integer part of \(h/a\), or sum the inverse squares directly if \(h<a\). Summing over \(h\le H\) and dividing by the total mass, which is at least one, gives
\[
 \Pr\{1<\gcd(H-(H+X),N)<N\}=O((1+\log H)^2/p).
\]
In particular on balanced semiprimes this translated sampler and the true shifted angular law differ in total variation by at least \(1/8-o(1)\). This comparison applies to translating the known label by \(H\).
