# Calibrating a quadratic projection of the resolving echo

Let \(N=pq\) for distinct odd primes, \(2\le U<p\), and \(\alpha=U/p\). At a uniform nonzero Fejér bin of width \(U\), take two independent posterior harmonics \(J,J'\) at that same bin. Write \(E(c)=\mathbb E\cos(2\pi c(J-J')/p)\). Let \(B\equiv1\bmod4\) be an auxiliary prime coprime to \(N\), \(\chi=(\cdot/B)\), and \(c_t=\operatorname{round}(Nt/B)\) for \(1\le t<B\). On \(3/5\le\alpha\le9/10\), the *actual* projected mean satisfies
\[
 \left|\frac1{B-1}\sum_{t=1}^{B-1}\chi(t)E(c_t)
             -\chi(q)A_B(\alpha)\right|<4/p,\qquad
                  A_B(\alpha)>\frac1{20\sqrt B}.                     \tag{1}
\]
If the public Jacobi test gives \((B/N)=-1\), choosing the naming unit \(d=B\) designates the prime \(p\) at which \(B\) is a square. Quadratic reciprocity gives \(\chi(p)=1,\ \chi(q)=-1\). After trial division through \(80\lceil\sqrt B\rceil\), stopping at \(\lfloor\sqrt N\rfloor\), the sign in (1) is therefore known. These tests cost polynomial work in \(\log N\) and the numerical \(B\). Changing the auxiliary prime \(B\) in this naming rule can change which prime is named. This extends the use of quadratic naming for folded widths to a weighted average of reciprocal-lag echoes. [Earlier naming and alignment](when-two-exact-folded-grids-can-be-aligned.md) · [Quadratic tests for rational widths](rational-width-parity-and-factor-residues.md)

## Proof of the projection bound

Put \(T_\alpha(x)=(1-|x|/\alpha)_+\) on \(\mathbb R\), and \(F_\alpha(x)=\sum_{k\in\mathbb Z}T_\alpha(x-k)^2\). For \(x=\operatorname{dist}(c/p,\mathbb Z)\) let \(u=T_\alpha(x)\), \(v=T_\alpha(1-x)\). Averaging the relative phase over nonzero bins gives the correction term in the exact echo \(u^2+v^2-2uv/(U-1)\). On \(0\le x\le1/2\) the derivative where both terms occur is \(-2(u-v)/\alpha\), and its one-term derivative is \(-2u/\alpha\). Thus the even periodic \(F_\alpha\) is \(2/\alpha\)-Lipschitz. Also \(2uv\le1/2\), since \(u+v=2-1/\alpha\le1\) in the overlap. Rounding shifts \(c_t/p\) from \(qt/B\) by at most \(1/(2p)\). Thus \(|E(c_t)-F_\alpha(qt/B)|\le1/U+1/[2(U-1)]\le2/U<4/p\), including \(B=5\). [Exact nonzero-bin echo](difference-of-two-harmonics-at-a-random-bin.md)

Define \(A_B(\alpha)=(B-1)^{-1}\sum_{t=1}^{B-1}\chi(t)F_\alpha(t/B)\). Multiplication by \(q\bmod B\) gives the factor \(\chi(q)\) in (1). For \(n\ne0\), integrating the squared tent twice gives the Fourier coefficient
\[
  \widehat F_\alpha(n)=\frac1{\pi^2\alpha n^2}
         \left(1-\frac{\sin(2\pi n\alpha)}{2\pi n\alpha}\right).
\]
The coefficients are absolutely summable. The constant term cancels against \(\chi\), and the quadratic Gauss sum at \(n\) is \(\chi(n)\sqrt B\), including zero for \(B\mid n\). Since \(\chi(-1)=1\), combining \(n\) and \(-n\) gives
\[
 A_B(\alpha)=\frac{2\sqrt B}{(B-1)\pi^2\alpha}
 \left(L(2,\chi)-\sum_{n\ge1}
            \frac{\chi(n)\sin(2\pi n\alpha)}{2\pi\alpha n^3}\right).
\]
The Gauss sum sign uses the positive square root for the phase \(e^{2\pi i t/B}\). [Murty and Pathak, Theorem 1.1](https://ncatlab.org/nlab/files/RamMurtyPathak-GaussSum.pdf#page=1)

The Euler product gives \(L(2,\chi)\ge\prod_\ell(1+\ell^{-2})^{-1}=\zeta(4)/\zeta(2)=\pi^2/15\), where \(\ell\) ranges over primes. The absolute value of the subtracted term is at most \(\zeta(3)/(2\pi\alpha)\). Using \(\zeta(3)\le5/4\) by the integral test, \(3<\pi\), and \(\pi^2<10\), the bracket exceeds \(3/5-25/72=91/360\). The prefactor exceeds \(2/(9\sqrt B)\). This proves (1). This determines the sign for the specified name, while the numerical value of the whole projected mean at an arbitrary good width still depends on \(\alpha\).

## Pointwise calibration at \(B=5\)

Assume \((5/N)=-1\) and choose \(d=5\). Then \(q\equiv\pm2\bmod5\), so \(\operatorname{dist}(qt/5,\mathbb Z)\) is publicly known for all four lags. At the reference ratio \(\alpha_0=3/4\), the two values of \(F_{\alpha_0}\) are exactly \(121/225\) at distance \(1/5\) and \(58/225\) at distance \(2/5\). A sign with either mean \(z\) is drawn with plus probability \((1+z)/2\).

For rational \(0<\epsilon\le1/4\), trial-divide through \(\lceil2048/\epsilon\rceil\) or \(\lfloor\sqrt N\rfloor\), whichever is smaller. On surviving inputs a public list contains a resolving width where these four rational means all approximate the corresponding **true** \(E(c_t)\) to error less than \(\epsilon\). Take \(M=\lceil64/\epsilon\rceil\) and the integers \(2^j+\lceil k2^j/M\rceil\), \(0\le k\le M,\ 0\le j\le\lfloor\log_2 N\rfloor\), keeping widths between 2 and \(N\). In the dyadic interval containing \(3p/4\) one listed width satisfies \(0\le U/p-3/4\le1/M+1/p\) by rounding upward. This ratio lies in the good interval. For fixed \(0\le x\le1/2\), the sum of the absolute \(\alpha\)-derivatives of the two squared positive parts is at most \(2(x+1-x)/\alpha^2<6\) there. Including the preceding echo error gives at most \(6/M+10/p<\epsilon\). The list, trial divisions, and coins have total expected cost polynomial in \(\log N,\epsilon^{-1}\) and the input precision length. The guarantee concerns a favorable attempted width whose index remains unknown.

There is also an exact support test at narrower widths. For \(p>32B\) and \(5p/(4B)\le U\le7p/(4B)\), let \(k\) denote the least absolute residue magnitude of \(qt\bmod B\). If \(k\ge2\), then \(\operatorname{dist}(c_t,p\mathbb Z)\ge2p/B-1/2>U\), so \(E(c_t)=0\) exactly. If \(k=1\), the distance \(D\le p/B+1/2\) satisfies \(D/U<13/16\). Since \(U<p/2\), just one tent contributes and \(E(c_t)=(1-D/U)^2>9/256\). Under the same \(d=B,\ (B/N)=-1\) rule, all \(t\) with \(\chi(t)=1\) have \(k\ge2\) because \(\chi(qt)=-1\) and \(\chi(\pm1)=1\). Their true sign law is a fair coin. For \(B=5\) the quadratic class determines \(k\) completely. Larger auxiliary primes can leave several antipodal pairs in a quadratic class. Independent posterior sampling and consistent naming across a growing CRT list remain open.
