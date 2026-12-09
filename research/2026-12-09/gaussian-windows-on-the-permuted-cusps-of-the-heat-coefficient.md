# Gaussian windows on the permuted cusps of the heat coefficient

Let \(q=2^m,\ m\ge12,\ 0<N\le q/(64m)\), and \(8m\le V\le16m\). Write \(e(v)=\exp(2\pi iv)\), \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\) and \(\tau_a=(a+iV)/q\). For the single inverse-cusp Fourier coefficient one can use \(V=2\pi m/\log 2\); the linear projector on this side of the modular transformation is \(e(-Na/q)\). We allow either parity of \(N\). [Single-coefficient normalization](a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md)

Set \(W=8\sqrt m,\ C_0=\lfloor\sqrt q/(512m)\rfloor\), and choose any subset \(\mathcal C\subseteq[1,C_0]\) of integer denominators. Define the **unnormalized**, periodized Gaussian reading
\[
 Z_{\mathcal C}=\sum_{c\in\mathcal C}\ \sum_{h\bmod c}^{*}\
     \sum_{a\in\mathbb Z\ {\rm odd}}
 e(-Na/q)\exp[-(a-qh/c)^2/(2W^2)]\,A(\tau_a).                  \tag{1}
\]
Here choose one representative for each \(h\bmod c\); translating it by a multiple of \(c\) just reindexes \(a\) by a multiple of \(q\). The centers are primitive fractions, including \(0/1\). This weights the original finite \(q\)-grid by Gaussians periodized modulo \(q\). Overlaps are counted by the indicated sum.

There are two common, polynomial-bit integrals \(I_0,I_2\) such that, uniformly over all these subsets,
\[
 Z_{\mathcal C}
 =\tfrac12 I_0\sum_{c\in\mathcal C}c_c(N)
   +\tfrac12 I_2\sum_{c\in\mathcal C}c_c(N)/c^2+O(q^{-10}).    \tag{2}
\]
Here \(c_c(n)=\sum_{a\bmod c}^{*}e(an/c)\) is the Ramanujan sum. The same bound allows arbitrary coefficients of modulus at most one on the selected rows. The error estimate bounds the entire signed difference in the unnormalized sum. The two displayed arithmetic sums retain their evaluation costs.

## Modular reduction in the Gaussian window

Write \(s=a-qh/c\) and \(k=ca-qh\). The transformation with bottom row \((c,-h)\) has height \(qV/[c^2(s^2+V^2)]\) and gives
\[
 B_c(s)=\frac1{24}
    \left(1-\frac{q^2}{c^2(s+iV)^2}-\frac{6iq}{\pi(s+iV)}\right)
\]
as the constant-term approximation to \(A(\tau_a)\). This sign follows from \(E_2(\gamma\tau)=(c\tau-h)^2E_2(\tau)-(6i/\pi)c(c\tau-h)\). At \(|s|\le128m\), \(c\le C_0\) guarantees transformed height at least \(100m\). The absolute error per address is \(O(q^2 e^{-200\pi m})\), using the prefactor \(|c\tau-h|^{-2}\le q^2\) and the Fourier series bound \(\sigma_1(n)\le n^2\). [Weight-two transformation](simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive)

At all real \(s\), \(|B_c(s)|\ll q^2\) and \(|A(\tau_a)|\ll q^3\) by its direct series. At \(|s|>128m\), half the Gaussian exponent supplies a factor \(e^{-64m}\). Each center has total remaining Gaussian weight \(O(1+W)\) on the integer line. There are at most \(1+C_0^2\) centers, and if \(C_0=0\) the sum is empty. These estimates bound the total error of replacing \(A\) by \(B_c\) in (1) by \(O(q^{-20})\). The total original *address weight* of these windows, with no modular amplitude, is \(O(W C_0^2)=O(q/m^{3/2})\) when \(C_0\ge1\). That count alone does not estimate their share of a particular signed Fourier coefficient.

## Exact harmonics of a row

Put \(c=d c_0\) with \(d\) a power of two and \(c_0\) odd. Here \(d<q\), \(q_0=q/d\) is even, and \(k'=c_0 a-q_0 h\) is odd with \((k',c_0)=1\). Conversely any such \(k'\) requires \(h\equiv-\bar q_0 k'\pmod {c_0}\), with all unit choices modulo \(d\). Each such \(h\bmod c\) gives an odd \(a=(k'+q_0h)/c_0\), and \(s=k'/c_0\). In the phase
\[
 e(-Na/q)=e(-(N/q)s)e(-Nh/c)
\]
the CRT sum over the allowed \(h\)'s is \(c_d(N)e_{c_0}(N\bar q\, k')\). Indeed the \(c_0\)-character acquires an additional factor \(\bar d\bmod c_0\), and the \(d\)-unit character is multiplied by a unit modulo \(d\). This also holds for \(d=1\) or \(c_0=1\) using the trivial modulus-one character.

Let \(f_c(s)=B_c(s)\exp(-s^2/(2W^2))\), \(\xi=N/q\), and \(\widehat f_c(v)=\int_{\mathbb R}f_c(s)e(-vs)\,ds\). Split \(k'\) into unit classes modulo \(2c_0\). The function and all its real derivatives decay faster than any inverse power, so Poisson summation on each class gives the exact elementary row
\[
 \frac{c_d(N)}2\sum_{j\in\mathbb Z}
      c_{2c_0}(2N\bar q+j)\,\widehat f_c(\xi+j/2).               \tag{3}
\]
An inverse \(\bar q\) in this formula is taken only modulo \(c_0\), and its choice does not affect the argument modulo \(2c_0\). For instance each translate has spacing two in \(s\), giving the factor \(1/2\) and the frequencies \(j/2\). At \(j=0\), multiplicativity and \(c_2(2v)=1\) give the coefficient \(c_c(N)/2\). If \(N\) is odd the factor \(c_d(N)\) is zero for \(d\ge4\), and equals \(-1\) for \(d=2\).

For \(v\ne0\) shift the integral by \(-i\,\operatorname{sign}(v)V/2\). No pole is crossed, and the Gaussian controls the vertical sides. On the shifted line its absolute value is \(\exp(V^2/(8W^2))\exp(-s_{\rm real}^2/(2W^2))\). Consequently
\[
 |\widehat f_c(v)|\ll W(1+q/V+q^2/(c^2V^2))\,
                    \exp(V^2/(8W^2)-\pi V|v|).
\]
Here \(V^2/(8W^2)\le m/2\) and \(\pi V(1/2-\xi)\ge4\pi m-\pi/8\). Higher nonzero harmonics gain at least \(4\pi m\) in the exponent for each further unit of \(|j|\). Since \(|c_d(N)c_{2c_0}(\cdot)|\le2c\) and \(\sum_{c\le C_0} c\ll q\), their summed contribution is \(O(Wq^3 e^{-(4\pi-1/2)m})=O(q^{-10})\). Finally \(\widehat f_c(\xi)=I_0+I_2/c^2\), by separating the two powers of \(c\) in \(B_c\). This proves (2).

For \(V\) rational or given by the displayed elementary function of \(m\), both integrals admit absolute error \(2^{-b}\) in polynomial work in \(m,b+1\) and the written parameter lengths. Truncate at \(|s|\le C W\sqrt{b+m+1}\) using the Gaussian and the real bound \(O(q^2)\). On each real panel of length at most \(1/4\), a disk of radius \(1/2\) about its center avoids the pole; the rational factors, Gaussian, and the linear character have modulus \(O(q^2)\) there. Real-node polynomial interpolation and exact polynomial integration with degree \(O(b+m+\log(b+2))\) suffice per panel. This also prices \(I_2\) before any division by \(c^2\).

## What the window preserves

For a factored list of denominators, (2) gives a common two-integral computation and elementary Ramanujan sums, including the exact \(N\)-dependent gcd at each selected denominator. Whenever \((c,N)=1\), its multiplier is just \(\mu(c)\). Thus replacing \(c_c(N)\) by \(\mu(c)\) on a list of coprime denominators introduces only the stated harmonic error relative to the actual windowed sum. The common integrals still depend on \(N/q\), and a rule that chooses the list can also depend on \(N\). A succinct, numerically long list requires its own summation argument. [Complete-row comparison](semiprime-recovery-2026-12-01/ramanujan-rows-and-eisenstein-coefficient-extraction.md)

The original inverse-cusp table uses the partner point \((-\bar a+i/V)/q\). Its value of \(A\) is a known constant plus \(-V^2 A(\tau_a)\) by the same weight-two transformation. If a window is put on those actual entries, the constant must also be windowed. Its contribution follows (3) with \(B_c\) replaced by a constant, with the same exponential decay. Equivalently one can window the series after the unwindowed constant has already canceled. Multiplication by \(V^2\) leaves the errors well within the \(qm^2\) absolute tolerance of the native reading. Replacing a Gaussian by a hard indicator changes its Fourier decay. The complementary signed mass of the native reading and the cost of aggregating its hard boundaries remain open here.
