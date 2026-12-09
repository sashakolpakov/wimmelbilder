# Physical divisor subtraction and squared cusp readings

Fix an input band \(U\le N\le2U\), with \(3\nmid N\), \(X=\sqrt U\), \(M=H^2\) the smallest power of nine strictly above \(2U\), and \(q=2M\). Thus \(2U<M\le18U\). Set \(m=\lceil\log_2q\rceil,\ V=8m,\ t=2\pi V/q,\ G(s)=\exp(-s^2/(2W^2))\). Use \(W=8\sqrt m\) unless a different width is specified. Each width is fixed before the draw on its band or table entry. A numerical evaluation uses a rational width or a descriptor evaluable to the working precision in polynomial bit time, as for the default. Write \(e(z)=\exp(2\pi i z)\) and \(C_0=\sqrt{2\pi}W/3\).

## One physical numerator class

For any unit \(u\bmod H\), let \(Y_u(N)\) be \(2e^{tN}/(qC_0)\) times the full Gaussian cusp row restricted to numerators \(x\bmod M\) with \(x\equiv u\bmod H\). At offset \(s\in1+2\mathbb Z\) the original argument is \((s+2x+iV)/q\). Expanding its positive Fourier series and summing \(x=u+Hj\) gives
\[
 Y_u(N)=\frac{2H e^{tN}}{qC_0}
 \sum_{s\in1+2\mathbb Z}G(s)
 \sum_{\substack{l\ge1\\ l\equiv N\ (H)}}\sigma_1(l)e^{-tl}
            e\!\left((l-N)\left(\frac{s}{q}+\frac{u}{M}\right)\right).       \tag{1}
\]
The inner frequency sum is absolutely bounded by \(\sum_{l\ge1}l^2e^{-tl}\), so this interchange is valid. The exponential in (1) is independent of the choice of lift of \(u\) on the progression.

Alternatively transform the series at \(x/M\) first. The elementary term is independent of \(j\) before its projector, and \(\sum_j e(-Nj/H)=0\). The inverse expansion \(\overline{u+Hj}\equiv\bar u-Hj\bar u^2\bmod M\) leaves precisely the modes \(B\equiv Nu^2\bmod H\). In the convention \({\rm Kl}_M(N,B)=\sum_v^* e((Nv+B\bar v)/M)\) of the whole-class evaluator, the physical class \(u\) corresponds to the stationary term \(v=-u\). Thus \(Y_u+Y_{-u}\) is exactly the normalized whole mode class at \(r=[Nu^2]_H\). Each half can also be evaluated by retaining its own stationary term whenever its inverse slope has the supplied small rational description. These assertions apply to the unmodified divisor series. [Whole-class evaluator, equations (1)–(6)](whole-residue-classes-of-modes-in-a-large-gaussian-cusp-row.md) · [Complete inverse-class packets and their level identity](semiprime-recovery-2026-12-01/complete-inverse-class-packets-and-cusp-cylinder-contrasts.md)

Taking \(M\asymp U\) here changes the normalization guard to \(tN\le8\pi m\), which costs \(O(m)\) bits. All the offset and projected heat estimates for the commensurate grid \(q=2M\) still apply with that guard. For the full unmodified row, the two Gaussian combs give the uniform relative multiplier error \(O(e^{-2\pi^2W^2/36})\). At the default width the normalized error is \(O(q^3e^{(8\pi-128\pi^2/36)m})=o(1)\), since \(8\pi-128\pi^2/36+3\log 2<0\). The odd-address projection has positive indices \(N+jM,\ j\ge0\); the terms for \(j\ge1\) have total normalized size \(O(M^2 e^{-8\pi m})\). Hence the sum of the unit-class readings still rounds to \(\sigma_1(N)\) for large \(U\). The factorization of the input has played no role in choosing \(M\).

## An exact correction from small divisors

For a supplied integer \(D\ge1\) define \(b_D(l)\) as the part of \(\sigma_1(l)\) from unordered factor pairs whose smaller factor is at most \(D\). A pair \((d,k)\) with \(d<k,\ dk=l\) contributes \(d+k\), and \(l=d^2\) contributes \(d\). In (1) replace \(\sigma_1(l)\) by \(b_D(l)\). The resulting correction can be evaluated to absolute error \(2^{-b}\) in \(O(D)\) geometric-series evaluations per retained odd offset, uniformly in \(u\). No factorization of any neighbor \(l\) is needed.

Indeed fix \(s\), write \(\theta=s/q+u/M\), and enumerate \(1\le d\le D\) with \(3\nmid d\). Compute the least \(k_0>d\) congruent to \(N d^{-1}\bmod H\). Put \(z=\exp(-td)e(d\theta)\) and \(\rho=z^H\). Before the common \(e(-N\theta)\) factor, the whole contribution of \(k>d\) is
\[
       z^{k_0}\left(\frac{d+k_0}{1-\rho}
                         +\frac{H\rho}{(1-\rho)^2}\right).
\]
Add \(d e^{-td^2}e(d^2\theta)\) when \(d^2\equiv N\bmod H\). Each eligible pair has exactly one smaller factor, so the formula includes its full contribution once. The bound \(|1-\rho|\ge1-e^{-tdH}\gg\min(1,md/H)\) ensures polynomial bit precision even when the phase happens to be very close to an integer. The phases are rational and can be reduced exactly before exponentiation. Gaussian truncation at \(|s|\le C W\sqrt{b+m+\log(2+W)}\) follows from \(0\le b_D(l)\le\sigma_1(l)\le l^2\), with a sufficiently large absolute \(C\). Summation and normalization need \(O(b+m+\log(2+D+W))\) bits beyond fixed polynomial arithmetic overhead. Subtracting this correction from a priced unmodified class therefore prices the complementary contribution of pairs with both operands larger than \(D\). The price includes the numerical \(D\).

## What remains after freezing the product residue

In (1) replace \(\sigma_1(l)\) by any coefficients \(a_{R,u}(l)\) chosen before the input draw for each class \(R=N\bmod H\) and \(u\). Assume \(|a_{R,u}(l)|\le C(1+l)^A\) with fixed \(A\ge0\) and \(\log(2+C)=X^{o(1)}\), uniformly. Both the small-divisor correction and its complement satisfy this hypothesis independently of \(D\). After freezing \(R\), the allowed positive indices are fixed. The resulting half-row has the form
\[
                   e(-Nu/M)\,F_{R,u}(N).
\]
For \(8\sqrt m\le W=X^{o(1)}\), \(F_{R,u}\) extends holomorphically to disks of radius \(U/2\) about every real point of the band with log supremum \(O_A(\log(2+C)+m+W^2)\). In fact the \(l\)-series is bounded by \(O_A(C(1+t^{-1})^{A+1})\). On each disk \(|e(-ws/q)|\le e^{O(|s|)}\) and \(|e^{tw}|\le e^{O(m)}\). Completing the square in \(G(s)e^{O(|s|)}\) gives the bound as well as local uniform convergence. On constant many panels, Taylor approximation thus needs only subpower degree for absolute error \(2^{-b}\) when \(b=X^{o(1)}\).

For a signed reading where \(u\equiv y^{-1}\bmod H\) and \(k=dy-a_0H\ne0\) with \(d,|k|=X^{o(1)}\), freeze the additional factor of period \(|k|/\gcd(|k|,(ku-d)/H)\) in steps of \(H\). The smooth remaining phase contributes \(O(d/|k|)\) to the disk log bound. The full-table probability bound for direct factor-sum predictions now applies, including any of the physical corrections above. No period from the divisors up to \(D\) enters. [Phase period and full-table theorem](factor-sum-predictions-from-a-full-table-of-product-residues.md#application-to-a-whole-class-of-divisor-weighted-modes)

For the squared modulus \(|Y_u|^2\), the factor \(e(-Nu/M)\) cancels for **every** unit \(u\). The same holds on \(N\bmod H\) for a product of half-rows and conjugate half-rows whenever the sum of their \(u\)'s with conjugate factors counted negatively is divisible by \(H\). The remaining phase is then constant on that class. For the continuation of a conjugated smooth factor use \(\overline{F_{R,u}(\bar w)}\). Products of subpower degree and sums with coefficient absolute sum at most \(\exp(X^{o(1)})\) have the same subpower Taylor degree on each panel by the disk bounds. This includes a bounded-weight sum of intensities over **all** \(u\), even with a separate menu and separate fixed physical corrections at every \(R\).

Accordingly, on the balanced prime-pair law of the full-table theorem, a direct comparison of such a real scalar to \(\sigma_1(pr)\), with any additive polynomial calibration per table entry of subpower degree, can succeed to subpower absolute error only with probability at most \(X^{-1/3+o(1)}\). This statement even allows the scalars to be supplied exactly. It does not price an arbitrary modified half-row or arbitrary full sum of intensities. The actual acquisition here is the divisor correction, and the original signed target still requires a sum with its phases retained.
