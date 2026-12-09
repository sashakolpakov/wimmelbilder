# Subtracting a public reference at a factor-revealing angular label

Let \(N=pq\), where \(5\le p<q<2p\) are primes, and put \(H=\lceil\sqrt N\rceil\). There is an exact classical sampler for the joint Fourier power of the difference of two public signals. With numerators \(N,2N+1\) and spatial window \(1\le h\le3H\), the angular label \(k=2N\) has precisely one spatial row, \(h=3p\). Its probability per joint draw is \(\Theta(H^{-3})\). A second choice, with numerators \(N,1\) and window \(1\le h\le H\), has just the row \(h=p\) at \(k=0\), with probability \(\Theta(H^{-1})\). Both joint samplers take polynomial expected bit time in \(\log N\).

The single-signal calculation at \(2N\) already identifies \(3p\) as a witness and gives a separate rejection method that samples its original conditional law in \(\Theta(H)\) proposals. The reference subtraction here cancels every other row in the indicated window and gives the sampling price for the resulting change of signal. [Single-signal result](a-factor-revealing-nonzero-angular-label.md)

## Joint sampling of the difference

Write \(e(x)=\exp(2\pi i x)\), \(A(x)=\sqrt{x}(1+x)\exp[-\pi(x+1/x)]\), and \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\) with value one at zero. For a public integer numerator \(a\) and a public window \(I\) of positive integers, use
\[
 P_a(u,z)=\sum_{h\in I} A(h/H)e\!\left(hz+\frac{a\lfloor hu\rfloor}{h}\right)
                        \mathbf1_{(\lfloor hu\rfloor,h)=1},
 \qquad 0\le u,z<1.
\]
Integrating the angular cells, the coefficient at \((h,k)\), with \(k\in\mathbb Z\), is
\[
 C_{h,k}(a)=\frac{A(h/H)}h e(-k/(2h))\operatorname{sinc}(k/h)c_h(a-k),
 \qquad c_h(m)=\sum_{v\bmod h,\ (v,h)=1}e(mv/h).
\]
The prefactor is the same complex number for both numerators. Each single-signal joint law has normalizing mass \(T_I=\sum_{h\in I}A(h/H)^2\varphi(h)/h\), independent of \(a\), by Parseval. Both windows contain all integers in \([H/2,H]\). On this interval \(A\) is bounded below, and \(\sum_{h\le x}\varphi(h)/h=x/\zeta(2)+O(\log(2x))\) by Möbius inversion. Thus \(T_I\asymp H\). The full unwindowed mass is also \(\asymp H\) by exponential decay, so the existing exact joint sampler with a factored spatial row can be restricted to \(I\) by rejection with bounded mean cost. Its residue draw shifts by the supplied numerator, also when that numerator is one. [Exact single-signal sampler and cost](joint-angular-and-spatial-fourier-power-sampling.md)

Draw a fair mixture of the windowed laws for \(a,b\). Write \(c_1=c_h(a-k)\) and \(c_2=c_h(b-k)\), both real integers. Retain the draw with rational probability
\[
                \frac{(c_1-c_2)^2}{2(c_1^2+c_2^2)}.
\]
A zero denominator has zero proposal mass. The inequality \((c_1-c_2)^2\le2(c_1^2+c_2^2)\) bounds the coin by one. The unconditioned accepted weight at any pair is exactly \(|C_{h,k}(a)-C_{h,k}(b)|^2/(4T_I)\). From the supplied factorization of \(h\), both sums follow by multiplying their prime-power values or using \(c_h(m)=\mu(j)\varphi(h)/\varphi(j)\) with \(j=h/(h,m)\). This includes \(m=0\). Computing the coin has polynomial expected bit cost under the original label sampler.

Parseval on the same angular cells gives the full difference energy
\[
 E_I=2T_I-2\sum_{h\in I} A(h/H)^2\frac{c_h(a-b)}{h}.
\]
For the two choices below, \(m=|a-b|\) is \(N+1\) or \(N-1\). The absolute cross sum is \(O(\tau(m)\log(2H))\), since \(A\) is bounded, \(|c_h(m)|\le(h,m)\), and summing \(\sum_{d\mid(h,m)}d/h\) over \(h\le3H\) costs at most \(\tau(m)(1+\log(3H))\). The elementary bound \(\tau(m)=O(m^{1/4})\) follows from the prime-power product for \(\tau\). Indeed \(j+1\le2^j\le\ell^{j/4}\) at primes \(\ell\ge16\), and the finitely many smaller primes contribute a bounded factor beyond \(m^{1/4}\). Consequently \(E_I=2T_I+o(H)\). For finite smaller inputs positivity follows already from the surviving row below. The acceptance rate \(E_I/(4T_I)\) is bounded below by an absolute constant.

## Two isolated labels

First take \(a=N,b=2N+1\) and \(I=[1,3H]\cap\mathbb Z\). At \(k=2N\) the difference of row numerators is \(c_h(N)-c_h(1)\), which vanishes whenever \((h,N)=1\). Since \(q-p\ge2\),
\[
 q-\sqrt{pq}=\frac{q-p}{1+\sqrt{p/q}}>1,
 \qquad H<q.
\]
Also \(3H<3(\sqrt2 p+1)<5p\) for \(p\ge5\). Thus the only candidates are \(p,2p,3p,4p,q,2q\) that belong to the window. The nonzero integer zeros of \(\operatorname{sinc}(2N/h)\) eliminate \(p,2p,q,2q\). At \(4p\) both Ramanujan sums vanish because \(c_4\) vanishes at odd arguments. At \(3p\) the difference is \(-(p-1)-1=-p\), and \(\sin^2(2\pi N/(3p))=3/4\). This row is in the window. Its squared coefficient is exactly
\[
             \frac{3 A(3p/H)^2 p^2}{16\pi^2 N^2}.
\]
Here \(3p/H\) stays in a fixed compact subinterval of \((0,\infty)\). Division by \(E_I\asymp H\) gives \(\Pr(k=2N)=\Theta(H^{-3})\). Every such draw has \(\gcd(h,N)=p\).

Now take \(a=N,b=1\) and \(I=[1,H]\cap\mathbb Z\). At \(k=0\) the same difference \(c_h(N)-c_h(1)\) occurs, with sinc factor one. Since \(p\le H<\min(q,2p)\), the only surviving row is \(p\), where the difference is \(p\). Its squared coefficient is \(A(p/H)^2\asymp1\). Hence \(\Pr(k=0)=\Theta(H^{-1})\). Fresh joint draws followed by tests of the indicated labels take respectively \(\Theta(H^3)\) and \(\Theta(H)\) draws in expectation. These costs concern the two specified tests. Sampling by waiting for the isolated nonzero label costs more than the earlier rejection method on the original signal.
