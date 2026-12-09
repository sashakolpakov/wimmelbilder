# Exact four-sign cancellation in a Bessel Fourier coefficient

The companion analysis identified the four-sign pairing below. It strengthens the single-frequency calculation in [Bessel Poisson coefficients and divisor weights](bessel-poisson-coefficients-and-divisor-weights.md): the principal-logarithm terms cancel exactly after pairing both frequency signs. This addendum leaves that published note unchanged. It concerns fixed positive frequencies and an Abel limit, not a global Poisson summation theorem or a fast frequency-inventory algorithm.

Let \(N\ge2\), \(s\in\mathbb R\), \(|s|\le1/64\), and \(z=-N-s+i\). All square roots and principal logarithms use the slit plane \(\mathbb C\setminus(-\infty,0]\). For every pair of positive integers \(h,k\),
\[
\boxed{
 -8\pi^3z^{-1/2}\lim_{\epsilon\downarrow0}
 \int_0^\infty\!\int_0^\infty
 4x\sqrt{xy}\,K_1(4\pi\sqrt{zxy})\,
 e^{-\epsilon(x+y)}\cos(2\pi hx)\cos(2\pi ky)\,dx\,dy
 =\frac{k}{(z+hk)^3}.} \tag{1}
\]
The integral is absolutely convergent for every \(\epsilon>0\), and the displayed Abel limit exists. There is no principal-logarithm remainder in (1).

## The continued quadrant formula

Write \(\gamma=4\pi^2z\) and, for \(\sigma,\tau\in\{+1,-1\}\),
\[
 a_\sigma=\epsilon-2\pi i\sigma h,\qquad
 b_\tau=\epsilon-2\pi i\tau k.
\]
The linked note proves that
\[
 I(a,b;\gamma)=\int_{x,y>0}
 x\sqrt{xy}\,K_1(2\sqrt{\gamma xy})e^{-ax-by}\,dx\,dy
 =\frac{1}{\sqrt\gamma\,a^2b}
 \frac{(c^2-1)/2-c\Log_*c}{(c-1)^3},\qquad c=\frac\gamma{ab}, \tag{2}
\]
for \(\Re a,\Re b>0\) and \(\gamma\) in the slit plane, where
\[
 \Log_*c=\Log\gamma-\Log a-\Log b.
\]
At \(c=1\) the expression is removable. This is the analytic continuation of the positive-parameter Laplace calculation; it does not require its auxiliary real-\(t\) integration path to remain valid after poles cross that path.

Let
\[
 F(c)=\frac{(c^2-1)/2-c\Log_{\rm pr}c}{(c-1)^3},\qquad F(1)=\frac16.
\]
This principal-logarithm function is holomorphic on the slit plane. Put \(\vartheta=\arg z\in(\pi/2,\pi)\). As \(\epsilon\downarrow0\), the two equal-sign pairs have \(c\to-z/(hk)\), whose principal argument is \(\vartheta-\pi\); the mixed-sign pairs have \(c\to z/(hk)\), whose principal argument is \(\vartheta\). The limiting branch differences and normalized principal prefactors are

| Signs \((\sigma,\tau)\) | Limiting \(c\) | \(\Log_*c-\Log_{\rm pr}c\) | Principal prefactor after multiplication by \(-8\pi^3z^{-1/2}\) |
| --- | --- | --- | --- |
| \((+,+)\) | \(-z/(hk)\) | \(2\pi i\) | \(i/(2\pi z h^2k)\) |
| \((-,-)\) | \(-z/(hk)\) | \(0\) | \(-i/(2\pi z h^2k)\) |
| \((+,-)\) | \(z/(hk)\) | \(0\) | \(-i/(2\pi z h^2k)\) |
| \((-,+)\) | \(z/(hk)\) | \(0\) | \(i/(2\pi z h^2k)\) |

Indeed, \(\arg a_\sigma\to-\sigma\pi/2\) and \(\arg b_\tau\to-\tau\pi/2\). Also \(a_\sigma^2b_\tau\to8\pi^3i\tau h^2k\), so the principal prefactor is \(i\tau/(2\pi z h^2k)\). The limiting quotients avoid both the logarithm cut and \(c=1\), so each limit follows directly from (2). The branch differences in the table hold already for sufficiently small positive \(\epsilon\), with the corresponding finite-\(\epsilon\) quotient.

Only the \((+,+)\) term has a branch correction. Formula (2) gives that correction as
\[
 -8\pi^3z^{-1/2}
 \left(-\frac{2\pi i\sqrt\gamma\,b_+}{(\gamma-a_+b_+)^3}\right)
 \longrightarrow\frac{k}{(z+hk)^3}. \tag{3}
\]
The two equal-sign principal contributions cancel, and so do the two mixed-sign principal contributions. These cancellations are statements about their limits; exact cancellation at a common positive \(\epsilon\) is not required. Finally,
\[
 \sum_{\sigma,\tau\in\{\pm1\}}e^{2\pi i(\sigma hx+\tau ky)}
 =4\cos(2\pi hx)\cos(2\pi ky).
\]
Summing the four absolutely convergent damped integrals and then taking this finite sum of limits proves (1).

## Scope of the identity

Equation (1) acquires an exact closed expression for one four-sign coefficient of the full positive-quadrant kernel. It does not assert convergence of an undamped quadrant integral, exchange an infinite frequency sum with the Abel limit, or include axis and zero-frequency coefficients. A hard rectangle or wedge cutoff changes the integrals and requires its own endpoint terms.

The resulting positive-index coefficient series is itself absolutely summable:
\[
 \sum_{h,k\ge1}\frac{k}{(z+hk)^3}
 =\sum_{n\ge1}\frac{\sigma_1(n)}{(z+n)^3}=F_3(z).
\]
This regrouping is justified by \(\sum_n\sigma_1(n)/n^3=\zeta(3)\zeta(2)<\infty\) after ignoring finitely many initial terms. It identifies this particular coefficient series with the original divisor resolvent; it does not identify it with a full Poisson transform or provide a fast joint contraction. The exact cancellation therefore removes the earlier single-frequency principal remainder, while retaining the divisor-weighted right-hand side without approximation.
