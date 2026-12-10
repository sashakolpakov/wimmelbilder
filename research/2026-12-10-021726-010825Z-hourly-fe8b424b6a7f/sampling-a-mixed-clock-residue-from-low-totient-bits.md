# Sampling a mixed-clock residue from low totient bits

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), and let \(W\) be the time of the \(K\)-th success in independent trials of success probability \(1/B\). In the two-clock experiment, a uniform unit modulo \(n\) succeeds when it equals one. Take the public quota \(K\), the power of two \(d\), and one of the written periods \(q_j\) from the two-clock construction, \(1\le j\le L\). **Given the correct value \(b=B\bmod 2^j\), the entire residue \([W]_{A}\), \(A=dq_j\), has an exact sampler in expected \(\operatorname{poly}(L)\) bit work.** Consequently it also supplies both individual residues of this same timestamp and any written rotations, unit strides or interval marks of them. Work for reading or processing additional marks is separate. The sampler needs neither the remaining totient bits nor the prime factors of the input. Each new sample uses fresh randomness. [Clock construction and two-bit receiver](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md)

Here \(d\) is the least power of two at least \(L^2\). For sufficiently large \(n\), the public integers satisfy
\[
   32n\sqrt K\le A\le128n\sqrt K,\qquad
   K\gg n^4,\qquad \log K=O(L),\qquad
   K/A=t+2^{-j}+\xi,\qquad |\xi|\le C d^2/n^2
\]
for the written integer \(t=\lfloor\sqrt K/(64n)\rfloor\). These bounds follow by rounding \(q_j\) to the nearest integer congruent to one modulo \(d\). All constants below can be fixed from these bounds, the elementary estimates in the proof, and the public clock definition. Bounded small inputs can be factored directly.

## Interpolation at the known mean phase

Write \(e(s)=\exp(2\pi i s)\). For the centered frequency representatives \(-A/2<h\le A/2\) put \(\theta_h=2\pi h/A\), and define, for a real parameter \(x\),
\[
   G_x(\theta)=\frac1{1+x(e^{-i\theta}-1)},\qquad
   F_y(x)=\Re\sum_h e(-hy/A)G_x(\theta_h)^K
              \exp(-iKx\theta_h)\, e\big(h(b/2^j+\xi x)\big).
\]
At \(x=B\) the last two factors multiply to one because \(b\equiv B\pmod{2^j}\) and \(tB\) is an integer. Since \(G_B\) is the characteristic function of a positive geometric wait of mean \(B\), Fourier inversion gives \(F_y(B)=A\Pr(W\equiv y\bmod A)\). The real part in the interpolation also accounts for the unpaired frequency \(h=A/2\). We only use positivity at the true parameter.

Restrict \(x\) to \([n/(L+1),n]\), which contains \(B\): the \(i\)-th smallest distinct prime divisor is at least \(i+1\), so \(n/B\le L+1\). For large inputs \(x\ge2\). On this interval there are effective constants such that, simultaneously in \(y,j\),
\[
     |F_y(x)|\le C_0(L+1),\qquad
     |F_y'(x)|\le C_1\left(\frac{(L+1)^3}{n}
                         +\frac{d^2(L+1)^2}{n^2}+\frac1n\right).          \tag{1}
\]
Indeed \(|G_x(\theta)|^{-2}=1+4x(x-1)\sin^2(\theta/2)\). On the signed frequency range use \(\sin(\pi |h|/A)\ge2|h|/A\) and \(\log(1+s)\ge\tfrac12\min(1,s)\) for \(s\ge0\). This gives
\[
        |G_x(\theta_h)|^K
        \le\exp[-c_0\min(h^2/(L+1)^2,K)]
\]
with an effective absolute \(c_0>0\). Thus for \(l=0,1,2\), summing \(|h|^l|G_x(\theta_h)|^K\) costs at most \(C_l(L+1)^{l+1}+A^{l+1}e^{-c_0K}\), by comparison of the Gaussian sum to an integral. Here for \(l=0\) the zero-frequency summand is one.

To differentiate, set \(z=e^{-i\theta}-1\). The logarithmic derivative of \(G_x\) is \(-z/(1+xz)\). Since \(|1+xz|\ge1\), \(|z|\le|\theta|\) and \(|z+i\theta|\le\theta^2/2\), we obtain
\[
       \left|-\frac{z}{1+xz}-i\theta\right|\le(x+1)\theta^2 .
\]
The large term \(iK\theta_h\) cancels on differentiating the centered expression. The derivative of the \(h\)-summand is bounded in modulus by \(|G_x(\theta_h)|^K[K(x+1)\theta_h^2+2\pi|h\xi|]\). Use \(K(x+1)/A^2=O(1/n)\), the bound for \(\xi\), and the preceding sums to prove (1). This cancellation allows a coarse partial totient to decide most exact sampling comparisons.

## Deterministic partial totients and a single random comparison

Choose an integer \(H\ge2C_0(L+1)\) of order \(L+1\). Propose \(y\) uniformly modulo \(A\) and draw one independent uniform real \(V\in[0,1)\). Accept precisely when \(V<F_y(B)/H\). The acceptance probability is \(1/H\), and the accepted residue has the required law. To decide this comparison use trial cutoffs \(X=1,2,4,\ldots\), capped at the first power of two at least \(n\). At each cutoff form
\[
            x_X=n\prod_{p\mid n,\ p\le X}(1-1/p).
\]
Sequential trial division strips all copies of each found base, multiplying by its totient ratio only once; this takes \(O((1+X)\operatorname{poly}(L))\) bit work through cutoff \(X\). Each \(x_X\) is an integer. The missed factors imply \(0\le x_X-B\le n\sum_{p\mid n,\ p>X}1/p\le nL/X\). Hence (1) gives a deterministic bound \(|F_y(x_X)-F_y(B)|\le P_0(L)/X\) for one fixed polynomial \(P_0\), independent of the proposed site. Approximate \(F_y(x_X)/H\) with certified error at most \(1/X\) and combine these two guards. Read enough of \(V\) to enclose it to width at most \(1/X\). If the enclosures are disjoint the decision is exact. Otherwise go to the next cutoff, using the **same** \(V,y\). Once all factors are known, refine the comparison at \(B\) until it resolves; equality has probability zero.

For each fixed \(y\), reaching the next cutoff requires \(V\) to be within \(C(1+P_0(L))/X\) of the true fixed threshold. Thus the unconditioned expected trial-division charge from a given doubling is \(\operatorname{poly}(L)\), counting it only when reached. No assumption of uniformity after a previous comparison is needed. There are \(O(L)\) doublings. The numerical work at each ordinary cutoff is polynomial in \(L\). At the final comparison an unconditional tail bound \(\Pr(|V-F_y(B)/H|<2^{-s}\mid y)\le 2^{1-s}\) pays further bits even when reaching it depended on \(V\). Each proposal therefore has expected polynomial bit cost. Independent proposals with success probability \(1/H\) give the asserted total cost, also when the work of a proposal depends on its outcome.

For the numerical bound, at any trial value \(x_X\) the two compensating phases simplify to \(e(h(b-x_X)/2^j)\). At precision \(s\) absolute bits, truncate to \(|h|\le C(L+1)\sqrt{s+\log(2A)+1}\). If \(s+\log(2A)+1\le c_0K/4\), the preceding exponential bound makes the omitted tail less than \(2^{-s-2}\) for a suitable constant (use natural logarithms in the estimate). Otherwise evaluate all modes: \(\log A=O(L)\) and \(A=O(K)\), so there are only \(O(s+L+1)\) in this branch. The rational phases can be reduced modulo one before evaluation, and \(|1+x_X(e^{-i\theta_h}-1)|\ge1\) guards the division. Trigonometric functions can be enclosed to any written precision by range reduction and their power series. Binary powering of a modulus-at-most-one complex number to exponent \(K\) needs \(O(\log K)\) products; perturbation is at most \(O(K)\) times the input or individual roundoff error when guard precision exceeds \(\log_2 K+O(1)\). Allowing \(O(L+\log(2+s))\) additional absolute bits for multiplication by \(x_X\), powering and summation suffices. All enclosures have cost polynomial in \(L+s\). This completes the exact decision and the joint two-residue construction for the supplied \(j,b\). The extra input consists of the low bits used in that clock's mean phase; simultaneous residues for further periods on this same timestamp are a separate contract.
