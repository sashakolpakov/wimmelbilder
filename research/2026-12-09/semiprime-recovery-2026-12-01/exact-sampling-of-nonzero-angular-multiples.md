# Exact sampling of nonzero angular multiples with a generated modulus

Fix positive integers \(N,H,X\) with \(X\ge H\). Draw \(D\) uniformly from the integers in \([X,2X)\) independently of the public Fourier pair \((h,k)\). The joint experiment **conditioned on \(D\mid k,\ k\ne0\)** has an exact classical sampler with a bounded expected number of proposals and polynomial expected bit work in \(\log(2NHX)\). It returns \(D\), a factored \(h\), and the signed integer \(t\) with \(k=Dt\). The procedure uses the original numerator \(N\).

Write \(u_D=\Pr(k\ne0,D\mid k)\) in the original pair law at fixed \(D\). The generated modulus has probability \(u_D/\sum_{X\le e<2X}u_e\). Given its realized modulus the pair has the exact nonzero conditional law. A second draw from the algorithm generates a new modulus. [Joint Fourier source](joint-angular-and-spatial-fourier-power-sampling.md) · [Average mass of the divisibility event](random-angular-divisibility-and-zero-label-recovery.md)

## Sampling before the divisibility test

Use the notation \(A_h=(h/H)W(h/H)\), \(S_h=A_h^2\varphi(h)/h\), and \(\mathcal T=\sum_h S_h\asymp H\). The conditional residue \(r=k\bmod h\) has law \(p_h(r)=c_h(N-r)^2/(h\varphi(h))\), sampled prime power by prime power from the factors of \(h\). At \(k\ne0\) in that residue, the unnormalized pair weight is
\[
 w_{h,k}=S_h p_h(r)\,\frac{h^2\sin^2(\pi r/h)}{\pi^2 k^2}.
\]
Including one copy of this weight for every \(D\in[X,2X)\) dividing \(k\) gives total
\[
 M=\sum_{D,h,t\ne0}w_{h,Dt}=X\mathcal T\,\mathbb E_D u_D\asymp H^2/X.
\tag{1}
\]
Here and below \(h\) ranges over positive integers and \(t\) over signed nonzero integers. Both bounds in (1) follow from the linked average-mass proof. In particular its lower bound uses the actual even rows of this Fourier law.

Choose a geometric block \(b\ge0\) with probability \(2^{-b-1}\). Draw a uniform factored \(h\) in \(bH<h\le(b+1)H\), giving proposal mass \(q_h=2^{-b-1}/H\). Define
\[
 \Theta_h=\sum_{a\mid h}\frac{\varphi(a)}{a^2},\qquad
 \frac{\varphi(h)}{h}\Theta_h
 =\prod_{\ell^e\parallel h}(1-\ell^{-1})\big[1+(1-\ell^{-e})/\ell\big]\le1 .
\]
Choose \(a\mid h\) with probabilities proportional to \(\varphi(a)/a^2\) by independent prime exponents. Independently draw a positive integer \(v\) with probability \(1/(\zeta(2)v^2)\) and a fair sign. Put \(t=\pm av\). Since \(\sum_{a\mid g}\varphi(a)=g\), its proposal mass given \(h\) is exactly
\[
 \frac{g}{2\zeta(2)\Theta_h t^2},\qquad g=\gcd(t,h).
\]
For example a dyadic shell of magnitudes \([2^j,2^{j+1})\) of total probability \(2^{-j-1}\), uniform within the shell, gives a constant-factor rejection sampler for \(v^{-2}\). Its bit length has an exponential tail.

Independently generate \(r\) with law \(p_h\). Require \(g\mid r\) and solve \(tD\equiv r\bmod h\) by the Euclidean algorithm. The solutions are one class modulo \(h/g\). Count its \(L\) members in \([X,2X)\) by integer division. Restart when \(L=0\), otherwise choose one uniformly. Failure of the divisibility test also restarts the proposal.

## Exact acceptance and expected work

At a surviving triple the ratio of \(w_{h,Dt}\) to its unconditioned proposal probability is
\[
 B(h,t,D)=\frac{2\zeta(2)}{\pi^2}\,
 \frac{\Theta_h S_h}{q_h}\frac{h^2 L}{gD^2}\sin^2(\pi r/h).
\tag{2}
\]
Every positive-weight triple is reachable, and \(2\zeta(2)/\pi^2=1/3\). Since \(L\le1+Xg/h\), \(X\ge H\), and \(x=h/H\), (2) gives
\[
 B(h,t,D)\le \frac{2}{3}\frac{H^2}{X}\,2^b A_h^2(x+x^2)
 \le 64 H^2/X .
\]
For the last bound, on \(x\le1\) use \(b=0\) and \(A_h^2\le4\). On \(x\ge1\) use \(A_h^2\le4x^3e^{-2\pi x}\) and \(2^b\le e^x\). Accept with probability \(B/(64H^2/X)\). Each accepted triple has the required probability \(w_{h,Dt}/M\). Equation (1) gives a constant expected number of trials. This holds even when \(X/H\) is arbitrarily large.

All finite divisor weights are rational with polynomial bit length and can be computed from the factorization of \(h\) in polynomial bit work. Sampling the factored block takes \(b+1\) uniform factored-integer calls in expectation as in the joint source. Evaluate the sine on the reduced residue \(r/h\). Testing a zero residue is exact; comparison of the remaining computable acceptance probability with independent uniform binary digits uses polynomial expected work. Indeed the rational factors in (2), including \(2^b\), have polynomial bit length in the inputs, \(b\), and \(\log(2v)\). At requested absolute precision \(2^{-j}\) one can enclose the exponential and sine factors in polynomial work in those lengths and \(j\), truncating a sufficiently small exponential. The probability of needing more than \(j\) bits of accuracy is \(O(2^{-j})\). The block and shell lengths have all fixed moments. This prices failed trials, real comparisons, and the full output length.

## Which rows carry the factor probability?

At the matched height \(H\le p<2H\) of an odd balanced semiprime \(N=pq,\ p<q<2p\), the raw geometric row proposal has probability \(O(1/p)\) of being divisible by \(p\) or \(q\). This follows by summing \(O(e^{-c h/H}/H)\) on each progression. Constant mean proposals transfers this upper bound to the exact pooled sample. In the experiment that first draws \(D\) uniformly and then samples the **full** law on \(D\mid k\), let \(z=\Pr(k=0)\gg1/H\). The average probability contributed by \(k\ne0\) to a proper spatial gcd is at most
\[
 z^{-1}\,\mathbb E_D u_D\,\Pr_{\rm pool}(1<\gcd(h,N)<N)
 \ll H^2/(pX^2).
\tag{3}
\]
The separately normalized law has constant total spatial factor probability for \(X\ge H\). Consequently almost all of its useful spatial mass is on the zero label as \(p\) grows, even at \(X=H\).

One can also reject moduli sharing a factor with \(N\). For all sufficiently large balanced inputs the pooled sampler still needs only a bounded expected number of trials after this restriction. To verify the remaining mass, use even \(h\in[H/128,H/64]\). On these rows the complete-period average of \(c_h(N-D)^2\sin^2(\pi D/h)\) is \(\varphi(h)/2\), by pairing \(D,D+h/2\) as in the average-mass proof. The sum on \([X,2X)\) is at least \(X\varphi(h)/4\). At most \(4X/H\) values of \(D\) share either prime, and each deletes at most \(\varphi(h)^2\). Thus the retained sum is at least \(3X\varphi(h)/16\). The \(t=1\) terms give mass \(\gg \sum_h S_h h/X\gg H^2/X\), since these even rows have \(\sum_h S_h\gg H\) by the same totient mean on this fixed subinterval. This proves the bounded cost on unit moduli.

On those unit moduli, the chance that **any** of \(h,t,k\) yields a proper gcd is \(\Theta(H^{-2})\), uniformly for \(X\ge H\). For the spatial upper bound, fix a unit \(D\) and \(u\in\{p,q\}\). In a row \(h=uj\), \(|c_h(N-Dt)|\le j\) when \(u\nmid t\), and it is always at most \(uj\). Using the squared-sinc bound \(h^2/(\pi Dt)^2\) and summing \(t^{-2}\) over multiples of \(u\) gives
\[
 \sum_{j\ge1,t\ne0}w_{uj,Dt}
 \ll D^{-2}\sum_{j\ge1} j^2(uj/H)^2 W(uj/H)^2\ll D^{-2}.
\]
Sum over \(D\) and divide by the unit pool mass \(\gg H^2/X\). For the angular gcd, \(u\mid k\) is equivalent to \(u\mid t\) on unit moduli. In the proposal \(\Pr(u\mid v)=u^{-2}\) and the conditional probability \(\Pr(u\text{ divides }a\mid h)\) is at most \(\mathbf1_{u\mid h}/u\) by the prime-power weights. The proposal hits \(u\mid h\) with probability \(O(1/u)\). Constant total acceptance into the unit pool gives the same \(O(H^{-2})\) upper bound for the angular test.

For the lower bound use \(h=p,\ t=1\). A fixed positive fraction of \(D\in[X,2X)\) are coprime to \(N\) and satisfy \(\|D/p\|\ge1/32\), where the norm is distance to the nearest integer. Indeed the excluded neighborhoods contain at most \((X/p+2)(p/16+1)\) integers, and there are at most \(X/q+1\) multiples of \(q\); \(X/p>1/2\) makes the combined bound less than a fixed fraction of \(X\) for large \(p\). There \(c_p(N-D)=-1\), and \(w_{p,D}\gg X^{-2}\). The resulting mass \(\gg1/X\) divided by (1) proves the lower bound. These probabilities describe the stated gcd readings. They give no bound for other uses of the records.
