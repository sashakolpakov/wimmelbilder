# Factoring from a lag on two split-conic Fourier lines

Let \(n>1\) be odd, \(M=n^2\), \(L=\lceil\log_2(2n)\rceil\), and \(e_M(t)=\exp(2\pi i t/M)\). For the split conic \(T=\{(X,Y)\bmod M:X^2-Y^2=1\}\), put \(S(f)=\sum_{(X,Y)\in T}e_M(f_1X+f_2Y)\). Restrict each of two frequencies \(f^{(i)}\) to the affine line \(f^{(i)}_1-f^{(i)}_2=1\bmod M\), put \(y_i=f^{(i)}_1+f^{(i)}_2\bmod M\), and impose \(y_1=y_2\bmod n\). The pair has **one global normalization** with weight \(\lvert S(f^{(1)})S(f^{(2)})\rvert^{2m}\), for a positive binary integer \(m\). Equivalently, condition two groups of \(m\) independent conic Fourier-intensity samples on equality within each group and on these affine congruences for the two common frequencies.

**Physical lag receiver.** Only the residue \(\Delta=(y_1-y_2)/n\bmod n\) is needed. At one of the public powers \(m=2^j\le n\), a single draw gives \(1<\gcd(n,\Delta)<n\) with probability at least \(1/1024\), provided all prime factors exceed 16 and at least two are distinct. The division by \(n\) is well defined on a difference modulo \(n^2\) that vanishes modulo \(n\). If the supplier returns the frequencies, computing \(\Delta\) uses only their coordinates. Neither a square root nor an angular parameter is required in the readout.

## The affine line automatically selects unit squares

The units \(a=X+Y\bmod M\) parametrize \(T\) bijectively with \(X-Y=a^{-1}\). On the primitive line, \(y=f_1+f_2\) parametrizes the frequencies bijectively since two is a unit. Its amplitude is
\[
                 S(y)=\sum_{a\bmod M}^{*} e_M\big((ya+a^{-1})/2\big).
\]
On writing \(a=a_0+nk\), the sum over \(k\bmod n\) vanishes unless \(y=a_0^{-2}\bmod n\). This follows by expanding the inverse modulo \(n^2\) and summing the additive character with linear coefficient \((y-a_0^{-2})/2\bmod n\). Thus a nonzero amplitude requires a unit square \(y\bmod n\). Every root \(u^2=y\bmod n\) then lifts uniquely to a root \(z=u+nJ\) of \(y\bmod M\), by the linear congruence \(2uJ=(y-u^2)/n\bmod n\).

Fix any such \(z\). In every surviving class of \(a\bmod n\), choose the representative \(a=\zeta z^{-1}\) where \(\zeta^2=1\bmod M\). These representatives exhaust the classes by the same unique lifting, and the phase becomes \(\zeta z\bmod M\). Consequently
\[
               S(y)=n F_n(z),\qquad F_n(z)=\sum_{\zeta^2=1\ (M)}e_M(\zeta z).
\]
The value is independent of which root was chosen. For odd \(n\), the CRT factors of \(F_n\) are sums of two opposite-index characters of odd order, so each is nonzero. This also proves sufficiency of the unit-square condition. [The split chart for one conic Fourier frequency](lifting-the-centered-dual-norm-to-the-conic-fourier-law.md)

For any positive-weight pair \((y_1,y_2)\), there are exactly \(2^{\omega(n)}\) choices of a common low root \(u\bmod n\), one local sign per prime base. Once \(u\in[0,n)\) is chosen, the aligned lifts \(z_i=u+nJ_i\) are unique. Thus pushing forward the law on triples \((u,J_1,J_2)\) with global weight \(|F_n(u+nJ_1)F_n(u+nJ_2)|^{2m}\) gives precisely the physical pair law. Its physical partition function is \(n^{4m}/2^{\omega(n)}\) times the triple partition function. Squaring the two lifts gives the observable relation
\[
                    \Delta=2u(J_1-J_2)\pmod n.
\]
In particular its gcd is invariant under the choice of aligned root. The global triple law was previously used to make a particular signed cofactor visible at a power tuned to the largest whole prime power. For a full physical lag, it suffices that two components differ in whether the high digits coincide. [Globally normalized same-low replicas](heavy-cofactors-in-globally-normalized-same-low-replicas.md)

## A coincidence estimate uniform in the common low

Write \(D=p^e\parallel n\) for a whole prime power and \(P=n/D\). Given \(u\), set \(r=[2P^{-2}u]_{\mathrm{signed},D}\), \(\eta=r/D\), and choose \(|x_i|\le(D-1)/2\) from \(2P^{-2}z_i=r+Dx_i\bmod D^2\). CRT gives the local factor \(2\cos(\pi(x_i+\eta)/D)\) of \(F_n(z_i)\) up to sign. At fixed \(u\), each \(x_i\) has weights
\[
 w_m(x)=\cos^{2m}(\pi(x+\eta)/D),\qquad Z_m=\sum_{|x|\le(D-1)/2}w_m(x).
\]
The components and the two replicas are conditionally independent. Also \(x_1-x_2=2P^{-1}(J_1-J_2)\bmod D\), so \(D\mid\Delta\) exactly when \(x_1=x_2\). Its conditional probability is \(Z_{2m}/Z_m^2\). These statements allow any marginal on \(u\), including its actual weight proportional to the product of the local \(Z_m^2\).

Take \(d=\min_{D\parallel n}D\) over whole prime powers. For \(d>16\), some power of two satisfies \(d^2/256\le m\le d^2/128\). We have \(d^2\le n\) since at least two prime bases occur. For every \(D\ge d\) put \(\alpha=m/D^2\le1/128\). The site \(x=0\) and one of \(x=\pm1\) both have \(|x+\eta|\le1\). The inequality \(\log\cos v\ge-v^2\) for \(|v|\le\pi/3\) gives each weight at least \(e^{-2\pi^2\alpha}>4/5\). Since all weights are at most one,
\[
                          Z_{2m}/Z_m^2\le 1/Z_m<5/8 .
\]
At \(D=d\) we also have \(\alpha\ge1/256\). The upper bound \(\log\cos v\le-v^2/2\) for \(|v|<\pi/2\) gives
\[
 Z_m\le\sum_{x\in\mathbb Z}\exp[-\pi^2(x+\eta)^2/256]
       \le 2+16/\sqrt\pi<12.
\]
For the last inequality, bound the nearest term on each half-line by one and bound the rest by the corresponding Gaussian integral. Since \(|\eta|\le1/2\), the site zero has \(w_m(0)^2\ge e^{-\pi^2/128}>9/10\). Thus \(Z_{2m}/Z_m^2>1/200\) at \(d\). Choose any other whole component \(D\). Conditional on *every* common low, the probability of coincidence at \(d\) and disagreement modulo \(D\) exceeds \((1/200)(3/8)>1/1024\). Averaging proves the same bound for the global physical law. The resulting gcd is divisible by \(d\), while \(D\nmid\Delta\) makes it strictly less than \(n\). This argument includes repeated prime factors.

To factor an arbitrary input, remove primes through 16 and use ordinary primality and perfect-power tests. On each remaining composite with at least two prime bases, try the powers of two up to \(n\), testing every returned gcd. Restart with fresh draws until a proper factor is verified, then recurse. A batch has at most \(L\) calls and constant success probability. Independent answers within \(1/2048\) total variation per call still give constant success. This reduction charges the sampler at the indicated binary powers; the bit lengths of the modulus and power remain \(O(L)\).

There is an exact lower-precision observation. If \(m<d\), the Fourier expansion of \(\cos^{2m}(v)\) in \(e^{2iv}\) has indices from \(-m\) to \(m\). Summation over \(x\bmod D\) removes every nonzero index, so \(Z_m=D\binom{2m}{m}/4^m\) independently of \(r\). The global common \(u\) is then uniform among the units. Drawing one uniform unit by gcd rejection and returning its square twice gives the exact law of \((y_1,y_2)\bmod n\) in expected polynomial bit time. The full lag uses the additional digit modulo \(n^2\).
