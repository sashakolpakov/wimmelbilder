# Recovering exact square-residue counts from errors below the square-root scale

Fix \(\epsilon>0\). Given any procedure returning the midpoint count \(A(k)=\#\{x\bmod k:[x^2]_k<k/2\}\) to absolute error at most \(k^{1/2-\epsilon}\) at every odd \(k\), one approximate count suffices to recover the exact \(A(m)\) for any odd \(m\). Its argument has \(O_\epsilon(\log(2m))\) bits. The extra expected bit cost is polynomial for each fixed \(\epsilon\). This also holds for the count \(E(m)\) of even least square residues. Via the [single-count reduction](/tmp/factoring-from-a-single-midpoint-count-of-modular-squares-discussion.md), either approximation supports verified all-input factoring with polynomial expected overhead and constant-factor input-bit inflation. The approximation errors may be deterministic and may have either sign.

Write \(Z_m=\#\{x\bmod m:x^2=0\bmod m\}\) and \(S(m)=2A(m)-m-Z_m\). The midpoint formula gives \(S(m)=\sum_{d\mid m,\,d\equiv3\bmod4}v_d\), with \(v_d>0\), \(v_d\ll\sqrt d\log(2d)\), and \(v_{dt^2}=(t-(t/d))v_d\) for any odd prime \(t\nmid d\). Splitting divisors by valuation at a prime \(t>m\) gives
\[
 S(mt^2)-tS(m)=
 \sum_{d\mid m,\,d\equiv3\bmod4}(1-(t/d))v_d+
 \sum_{d\mid m,\,td\equiv3\bmod4}v_{td}.
\]
Thus
\[
       |S(mt^2)-tS(m)|\ll m^{3/2}\sqrt t\,\log(2mt),
\]
using at most \(m\) divisors and the uniform bound at indices \(d\) and \(td\). The formula \(Z_{mt^2}=tZ_m\) is exact by CRT. In particular the main term from zero square residues cancels without computing \(Z_m\) or factoring \(m\).

Choose a prime \(t\in[X,2X]\), \(X=\lceil(2m)^{C_\epsilon}\rceil\), by uniform slots and primality testing. If \(\widetilde A(mt^2)\) denotes the oracle output, compute
\[
            Y=\frac{m}{2}+
                    \frac{\widetilde A(mt^2)-mt^2/2}{t}.
\]
Then
\[
 |Y-A(m)|\ \ll\ m^{3/2}\log(2mt)t^{-1/2}
                    + m^{1/2-\epsilon}t^{-2\epsilon}.
\]
A sufficiently large effective fixed \(C_\epsilon>\max(6,1/\epsilon)\), together with a fixed enlargement of \(X\) for small \(m\), makes the error strictly smaller than \(1/2\). Rounding produces the exact integer. Dyadic prime sampling has polynomial expected bit cost. Finite-precision oracle replies can be taken rational with a constant allowance in the error by using the same enlarged window.

For \(E(m)\) replace \(v_d\) by \((2/d)v_d\) in the midpoint formula. This sign is unchanged on multiplying \(d\) by \(t^2\). The same error bound and zero-root cancellation therefore apply.

The other side of the exponent admits a deterministic estimate: \(Z_m\le\sqrt m\) and \(|S(m)|\ll\sqrt m\log(2m)\tau(m)=m^{1/2+o(1)}\), by the same divisor formula and the elementary divisor bound. For each fixed \(\eta>0\), returning \(m/2\) attains absolute error at most \(m^{1/2+\eta}\) for all sufficiently large \(m\), for either count. This exponent comparison leaves the accuracy at the exact square-root scale open.

For the earlier Gaussian sum \(H(m)\), take \(t\equiv1\bmod16\) in the same window. Its old terms at \(mt^2\) are \((1+t-(t/d))w_d\), and the additional terms \(w_{td}\) obey the same absolute size bound. Thus \(|H(mt^2)/t-H(m)|\ll m^{3/2}\log(2mt)/\sqrt t\), and coordinatewise rounding gives the same exact-from-approximate conclusion. A fixed system of interval counts with the requested componentwise accuracy supplies this Gaussian approximation by its bounded linear weights.
