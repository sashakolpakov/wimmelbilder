# Sampling raw parity conditional on an even window of first residues

Let \(n\ge3\) be odd, \(L=\lceil\log_2(2n)\rceil\), \(B=\varphi(n)\), and \(\rho=1-1/B\). A positive geometric wait \(G\) of mean \(B\) gives \(X=G-B\), \(U=[X]_n\), and \(Y=[X-B]_2\), where brackets denote least nonnegative residue. Given a nonempty interval \(I=[t,t+w-1]\subset[0,n-1]\) of **even** binary width, there is an exact sampler for the single bit \(Y\) conditional on \(U\in I\), in expected bit time polynomial in \(L\), uniformly over \(t,w\). The proof also covers cyclic intervals. The caller may choose each new window using earlier answers and receives an independent conditional draw there. This supplies the raw parity on the adjusted survivor and two-site readings of a usable minimum layer. [Physical readings and the fixed-residue formula](full-first-residue-and-a-conditional-second-interval.md#conditional-distribution-of-the-survivor)

## Two bounds on the conditional bias

For \(0\le u<n\), put \(z(u)=[u+B-1]_n\), \(q_u=\lfloor(u+B-1)/n\rfloor\), and \(\tau=n-B\). Given \(U=u\), the wait is \(G=1+z(u)+nT\), where \(T\) has mass \((1-\rho^n)(\rho^n)^k\) at \(k\ge0\). Thus \(u\) has marginal mass proportional to \(\rho^{z(u)}\), and \(Y=[1+z(u)+T]_2\) since \(n\) is odd. In particular the mean of the raw sign on the window is
\[
 \mu_I=\mathbb E[(-1)^Y\mid U\in I]
     =-c\frac{\sum_{u\in I}(-\rho)^{z(u)}}{\sum_{u\in I}\rho^{z(u)}},
 \qquad c=\frac{1-\rho^n}{1+\rho^n}.
\]
The exponents in cyclic order break into at most two runs of consecutive integers. Each alternating run, starting at \(z_0\) and of length \(m\), has absolute sum \(\rho^{z_0}|1-(-\rho)^m|/(1+\rho)\le1\). Every denominator summand is at least \(\rho^{n-1}\). Therefore \(|\mu_I|\le2\rho^{-n}/w\).

Call a window crossing if the adjacent sites \(\tau,\tau+1\) occur consecutively inside it. At all other site transitions \(z\) increases by one, including a possible transition from \(u=n-1\) to \(u=0\). If the window is noncrossing, it consists of a single exponent run of even length, for which the ratio of absolute sums is exactly \((1-\rho)/(1+\rho)\). Consequently
\[
               |\mu_I|=\frac{c}{2B-1}\le \frac1\beta,
               \qquad \beta=\frac n{L+1}\le B .
\]
For odd widths a single run has an additional factor \((1+\rho^w)/(1-\rho^w)\). In particular prescribed three-site windows already suffice for the threshold receiver. [Odd-window parity and verified recovery](factoring-from-parity-conditioned-on-a-first-residue.md#conditioning-on-three-consecutive-residues)

Here are effective public bounds. For the elementary lower bound \(B\ge\beta\), order the distinct prime divisors of \(n\) increasingly; the \(i\)-th is at least \(i+1\), so the product of their \(p/(p-1)\) is at most \(L+1\). For a sharper estimate set \(y=L\) and \(\sigma=1+1/\log y\), with natural logarithms. The factors with \(p>y\) have total logarithm at most \(L/y=1\). At \(p\le y\),
\[
 \sum_{p\le y}\log\frac{1-p^{-\sigma}}{1-p^{-1}}
 \le\frac1{\log y}\sum_{p\le y}\frac{\log p}{p-1}\le4.
\]
Indeed \(\lfloor y/p\rfloor\ge y/(2p)\), and \(\sum_{p\le y}\lfloor y/p\rfloor\log p\le\log(y!)\le y\log y\). The product at exponent \(\sigma\) is bounded by \(\zeta(\sigma)\le1+\log y\) by the integral test. Thus \(n/B\le e^5(1+\log L)\). Since \(B\ge2\), this gives \(\rho^{-n}\le\exp(2n/B)\le(4L)^{300}\). We may take the two public rational guards
\[
       g=\min(1,A_L/w),\qquad \eta=\min(1,1/\beta),
       \qquad A_L=2(4L)^{300}.
\]
They satisfy \(|\mu_I|\le g\) for all windows and \(\eta\le g\). Their bit lengths are \(O(L)\). The deliberately large exponent gives a simple uniform invoice.

## Certifying a noncrossing window

If \(I\) crosses, \(B\) belongs to the inclusive range \([n-t-w+2,n-t]\). Formally let \(H\) be the product of all even candidates from this range in \([2,n-1]\), using one for the empty product. A crossing implies \(B\mid H\). For cyclic input the same list consists of the admissible \(n-u\) for the first \(w-1\) sites of the cyclic window. Its length is at most \(w-1\).

In expected \(O(w\,\operatorname{poly}(L))\) bit work one can either completely factor \(n\) or certify \(B\nmid H\). Process unresolved divisors \(m\mid n\), with ordinary primality and perfect-power tests. On a remaining composite choose a uniform unit \(x\bmod m\) by gcd rejection, accepting any proper gcd as a split. Test \(x^H\bmod m\). If it differs from one, then \(B\nmid H\), since \(\varphi(m)\mid B\). If it equals one, try gcds with the successive powers in the squaring ladder starting at \(x^{H_{\rm odd}}\). Retry with a fresh base if neither test settles this divisor.

If the exponent of the unit group does not divide \(H\), at most half the units solve \(x^H=1\), by the kernel bound for a homomorphism. If that exponent divides \(H\), take two distinct prime-power factors of \(m\). A uniform unit has independent local orders, and the 2-adic valuation of either order has no atom greater than \(1/2\) in its cyclic unit group of even order. With probability at least \(1/2\) the valuations differ and a ladder gcd splits \(m\). Thus the mean number of unit trials per unresolved divisor is bounded. Primality, perfect-power reductions and split verification cover the whole factor tree. In particular, a noncrossing certificate from a subfactor applies to the original window. [Verified factor splitting from a multiple](factoring-from-parity-conditioned-on-a-first-residue.md#verifying-and-restarting)

For the linear dependence on \(w\), stream the written candidates. Raise the current residue successively to each candidate's odd part and add its 2-adic valuation to a binary counter. This yields \(x^{H_{\rm odd}}\); the counter specifies at most \(wL\) modular squarings. Record a proper ladder gcd when found. Computing all these quantities costs \(O(w\,\operatorname{poly}(L))\) bits of work per trial, including a regenerated candidate list at each node. The number of divisor nodes is \(O(L)\). All certificates are conclusive on the branch where they are used.

## One uniform threshold

Draw a single uniform real \(R\) in \([-1,1]\) by lazy bits. The intended output is \(Y=0\) if \(R\le\mu_I\), and \(Y=1\) otherwise. If \(|R|>g\), compare \(R\) with zero and return. If \(|R|\le\eta\), factor \(n\) by trial division and compare the held \(R\) with \(\mu_I\). On the remaining strip \(\eta<|R|\le g\), run the certificate procedure. Complete factors allow the same exact comparison with \(\mu_I\). A noncrossing certificate gives \(|\mu_I|\le\eta<|R|\), so comparison with zero suffices.

Once \(B\) is known, the displayed sums are finite geometric series on at most two runs, evaluable with binary exponents and polynomial guard precision. For example \(1-\rho=1/B\), \(1+\rho\ge1\), and the normalizing sum is at least \(w\rho^{n-1}\ge w/(4L)^{300}\). Fixed-point binary powering of a number in \([-1,1]\) through exponent \(n\) needs only \(O(L)\) extra fractional bits beyond the requested absolute precision. The rational strip endpoints have \(O(L)\) bits, so any nonempty signed strip has length at least \(2^{-O(L)}\). Given the strip and the independent certificate randomness, comparing the held uniform tape to \(\mu_I\) has an \(O(L)\)-bit precision guard followed by a geometric excess tail. Equality at any endpoint has probability zero.

The complete trial division on the smallest strip contributes at most \(\eta\,O(\sqrt n\,\operatorname{poly}(L))\). The certificate search costs at most \(g\,O(w\,\operatorname{poly}(L))\le A_L\operatorname{poly}(L)\) in expectation. These two charges and the ordinary bit arithmetic are polynomial in \(L\) for every even \(w\le n\), including windows whose true conditional mass is small. The sampler returns exactly the one raw parity bit. The proof and the odd-window comparison arose in discussion with the minimum-interval authors.
