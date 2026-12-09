# A Bessel Fourier coefficient retains the divisor resolvent

This note computes one Abel-regularized positive-frequency coefficient of the marked Bessel kernel. Its logarithmic branch correction is exactly the original divisor-resolvent summand. The isolated correction series is absolutely summable. This does not assert an unregularized quadrant Poisson formula, acquire its other terms, or price a sum over a numerical frequency inventory.

Throughout, square roots and unqualified logarithms are principal. Let
\[
 F_3(z)=\sum_{n\ge1}\frac{\sigma_1(n)}{(n+z)^3},\qquad
 \sigma_1(n)=\sum_{d\mid n}d,
\]
and eventually take \(z=-N-s+i\), where \(N\ge2\) is an integer and \(s\in\mathbb R\), \(|s|\le1/64\). The Bessel dual normalization motivating the calculation is
\[
 F_3(z)=\frac{\zeta(2)}{2z}-\frac1{4z^2}+\frac1{24z^3}
 -8\pi^3z^{-1/2}\sum_{n\ge1}\sigma_1(n)\sqrt n\,K_1(4\pi\sqrt{nz}). \tag{1}
\]
Here is a short derivation of (1). Put \(A(u)=\sum_{n\ge1}\sigma_1(n)e^{-2\pi nu}=(1-E_2(iu))/24\). The weight-two transformation, applied at \(iu\), gives
\[
 A(u)=\frac{1+u^{-2}}{24}-\frac1{4\pi u}-u^{-2}A(1/u),\qquad u>0.
\]
For the normalization and transformation law, see [Zagier, printed p. 736 (PDF p. 20)](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20) and the existing [Ramanujan-row source audit](ramanujan-rows-and-eisenstein-coefficient-extraction.md). For \(\Re z>0\), absolute convergence gives
\[
 F_3(z)=4\pi^3\int_0^\infty u^2e^{-2\pi zu}A(u)\,du.
\]
Substitute the displayed inversion. The three elementary integrals give respectively \(1/(24z^3)\), \(\zeta(2)/(2z)\), and \(-1/(4z^2)\). For the remaining series, the same [Bessel integral representation](https://dlmf.nist.gov/10.32.E10) used below gives
\[
 \int_0^\infty e^{-2\pi zu-2\pi n/u}\,du
   =2\sqrt{n/z}\,K_1(4\pi\sqrt{nz}),
\]
which proves (1) in that half-plane with the stated sign and constant. Both sides continue holomorphically to \(\mathbb C\setminus(-\infty,0]\): the defining resolvent series converges locally uniformly there, and the Bessel series does also because \(\Re\sqrt z\) has a positive lower bound on every compact subset of this slit plane and the Bessel terms decay exponentially in \(\sqrt n\).

The coefficient calculation below is direct and does not use a Poisson transformation of (1). Unfolding \(\sigma_1\) makes the marked kernel in the last sum \(x\sqrt{xy}K_1(4\pi\sqrt{zxy})\), on positive integer pairs \((x,y)\).

## 1. An exact quadrant Laplace integral

For
\[
 \mathcal U=\{(a,b,\gamma):\Re a>0,\ \Re b>0,
                \ \gamma\in\mathbb C\setminus(-\infty,0]\},
\]
define the absolutely convergent integral
\[
 I(a,b;\gamma)=\int_0^\infty\!\int_0^\infty
 x\sqrt{xy}\,K_1(2\sqrt{\gamma xy})e^{-ax-by}\,dx\,dy. \tag{2}
\]
It is jointly holomorphic on \(\mathcal U\). Indeed, near \(xy=0\), the factor \(\sqrt{xy}K_1(2\sqrt{\gamma xy})\) tends to \(1/(2\sqrt\gamma)\); on compact subsets of the parameter domain it is uniformly bounded in that region. At large \(xy\), the standard Bessel decay applies because \(\Re\sqrt\gamma>0\). The positive real parts of \(a,b\) control the two axes and infinity uniformly on compact parameter sets. These bounds also justify holomorphic parameter integration. The Bessel inputs here are [DLMF 10.30.2](https://dlmf.nist.gov/10.30.E2) and [10.40.2, with complex error bounds](https://dlmf.nist.gov/10.40#iii).

Initially suppose \(a,b,\gamma>0\). The integral representation [DLMF 10.32.10](https://dlmf.nist.gov/10.32.E10), after a change of variable, gives
\[
 \sqrt{xy}K_1(2\sqrt{\gamma xy})
 =\frac{x}{2\sqrt\gamma}\int_0^\infty e^{-xt-\gamma y/t}\,dt.
\]
Tonelli's theorem and elementary Laplace integrals therefore yield
\[
 I(a,b;\gamma)=\frac1{\sqrt\gamma}
 \int_0^\infty\frac{t\,dt}{(t+a)^3(\gamma+bt)}
 =\frac{F(c)}{\sqrt\gamma\,a^2b},\qquad c=\frac\gamma{ab}, \tag{3}
\]
where, for positive \(c\),
\[
 F(c)=\int_0^\infty\frac{u\,du}{(u+1)^3(u+c)}
 =\frac{(c^2-1)/2-c\log c}{(c-1)^3},\qquad F(1)=\frac16. \tag{4}
\]
For completeness, the partial fraction identity used to integrate is
\[
 \frac{u}{(u+1)^3(u+c)}=
 \frac{c}{(c-1)^3}\left(\frac1{u+c}-\frac1{u+1}\right)
 +\frac{c}{(c-1)^2(u+1)^2}-\frac1{(c-1)(u+1)^3}.
\]

On all of \(\mathcal U\), formula (3) means the continued closed expression (4) with
\[
 \log c\quad\hbox{replaced by}\quad
 \Log_*c:=\Log\gamma-\Log a-\Log b. \tag{5}
\]
This is not always the principal logarithm of the quotient \(c\). At \(\gamma=ab\), the sum \(\arg a+\arg b\) lies in \((-\pi,\pi)\), so \(\Log_*c=0\), and the apparent singularity at \(c=1\) is removable with value \(1/6\). Thus the closed expression is holomorphic on the connected domain \(\mathcal U\) and agrees with (2) by analytic continuation from positive parameters. The real-\(t\) integral in (3) is asserted only in its initial positive-parameter domain: its poles can cross that integration ray during continuation. It must not be reused unchanged in the later Fourier limit.

## 2. Positive frequencies and the exact branch correction

Fix positive integers \(h,k\), set \(\gamma=4\pi^2z\), and take
\[
 a_\epsilon=\epsilon-2\pi ih,\qquad
 b_\epsilon=\epsilon-2\pi ik,\qquad \epsilon\downarrow0.
\]
This is the Fourier sign convention with multiplier \(e^{2\pi i(hx+ky)}\) and Abel damping \(e^{-\epsilon(x+y)}\). The coefficient is defined by the limit of (2); the continued closed formula proves that this limit exists. For \(z=-N-s+i\), the limiting quotient is
\[
 c=-\frac z{hk},\qquad \Re c>0,\quad\Im c<0.
\]
Since \(\arg a_\epsilon,\arg b_\epsilon\to-\pi/2\), the continued logarithm in (5), for sufficiently small positive \(\epsilon\), is
\[
 \Log_*c=\Log_{\rm pr}c+2\pi i. \tag{6}
\]
At finite \(\epsilon\), use \(c=\gamma/(a_\epsilon b_\epsilon)\) in this identity. Replacing \(\Log_{\rm pr}c\) by \(\Log_{\rm pr}c+2\pi i\) in (3)--(4) changes the integral by
\[
 \Delta I=-\frac{2\pi i\sqrt\gamma\,b}{(\gamma-ab)^3}
 \longrightarrow-\frac{k\sqrt z}{8\pi^3(z+hk)^3}. \tag{7}
\]
Consequently, with exactly the normalization in (1),
\[
 \boxed{-8\pi^3z^{-1/2}\Delta I=\frac{k}{(z+hk)^3}.} \tag{8}
\]
No stationary-phase approximation has been used in this identity.

One can also retain the entire single coefficient explicitly. Define
\[
 \mathcal C_{h,k}(z)=-8\pi^3z^{-1/2}
 \lim_{\epsilon\downarrow0}I(a_\epsilon,b_\epsilon;4\pi^2z).
\]
Using the principal-logarithm function \(F\) in the right half-plane gives
\[
 \mathcal C_{h,k}(z)=\frac{k}{(z+hk)^3}
 +\frac{i}{2\pi z h^2k}\,F\!\left(-\frac z{hk}\right). \tag{9}
\]
This includes a controlled regular remainder at an exact divisor frequency. If \(hk=N\), then \(\Re(-z/N)\ge1/2\). The integral in (4), valid for \(\Re c>0\), gives \(|F(c)|\le1/(2\Re c)\le1\); also \(|z|\ge N/2\). Therefore
\[
 \left|\mathcal C_{h,k}(z)-\frac{k}{(z+N)^3}\right|
 \le\frac{k}{\pi N^3}. \tag{10}
\]
Equations (7)--(10) concern one full-quadrant Abel coefficient. They do not replace a finite-rectangle or wedge transform, whose boundaries change the coefficient.

## 3. Stationary rays explain the divisor term

At the oscillatory boundary \(z=-N+i0\), the leading Bessel exponential and the chosen Fourier multiplier have phase \(-2\pi\Phi_{h,k}\), where
\[
 \Phi_{h,k}(x,y)=2\sqrt{Nxy}-hx-ky.
\]
Its stationary equations are
\[
 h=\sqrt{Ny/x},\qquad k=\sqrt{Nx/y}.
\]
They force \(hk=N\); then the stationary set is the ray \((x,y)=(kt,ht)\), \(t>0\), and \(\Phi_{h,k}=0\) there. The Hessian has rank one, so this is a stationary ray, not an isolated nondegenerate critical point.

At the actual height-one point \(z=-N-s+i\), write \(\sqrt z=u+iv\), with \(u,v>0\). The exact oscillatory carrier has \(v\) in place of \(\sqrt N\). One may separate the displayed \(\sqrt N\)-phase from the residual factor \(e^{-4\pi i(v-\sqrt N)\sqrt{xy}}\), where \(v-\sqrt N=O(N^{-1/2})\) uniformly in the stated \(s\)-range. Thus the exact equality \(hk=N\) describes the boundary carrier geometry; it is not asserted as an exact stationary equation for the complete height-one integrand. The exact finite-height conclusion is instead (8), with its denominator \(hk-N-s+i\). This distinction avoids importing an unproved finite-height stationary-phase error estimate.

## 4. What can be summed, and what remains unacquired

The positive-frequency branch-correction series itself is absolutely convergent and satisfies
\[
 \sum_{h,k\ge1}\frac{k}{(z+hk)^3}
 =\sum_{n\ge1}\frac{\sigma_1(n)}{(z+n)^3}=F_3(z),\qquad
 \sum_{h,k\ge1}\frac{k}{|z+hk|^3}<\infty. \tag{11}
\]
For example, away from finitely many \(n\), the absolute summand is bounded by a constant times \(\sigma_1(n)/n^3\), whose series equals \(\zeta(3)\zeta(2)\). Hence grouping the isolated correction by \(hk=n\) is justified. This does not identify (11) with the total Poisson transform of the Bessel sum. In particular, this note does not interchange a full Fourier-frequency sum with the Abel limit, sum the principal-logarithm remainders in (9), or acquire axis and zero-frequency terms. Hard canonical cutoffs and the endpoint terms from an angular partition also remain separate tasks.

The exact coefficient therefore supplies a concrete normalization check on a proposed Poisson batching step: its positive-frequency branch contribution retains the original marked divisor resolvent, rather than eliminating it. No lower bound for a different global contraction is claimed, and no fast global scalar supplier follows merely from the closed one-frequency formula.
