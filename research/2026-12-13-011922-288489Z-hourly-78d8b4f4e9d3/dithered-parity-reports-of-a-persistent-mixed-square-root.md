# Dithered parity reports of a persistent mixed square root

Alexander Kolpakov — Thanksgiving 2026

An unknown nontrivial square root of one can define a joint parity experiment without being supplied numerically. When its multiplier is freshly dithered through a sufficiently long public arithmetic interval, a classical algorithm either finds a proper divisor or simulates the joint interval reports to prescribed total variation accuracy. The same statement holds for fixed-order affine reports and for adaptive fresh dithers of one persistent hidden root. The sampler returns the reports, not the numerical multiplier. At a one-point dither the stated cost is numerical; the theorem does not supply the undithered factor-bearing bit for free.

## The observation and its public replacement

Let \(n\) be odd and let a latent residue \(w\) satisfy
\[
             w^2=1\pmod n,\qquad w\ne1,-1\pmod n.
\]
It may be any such root, or have any distribution on them. Draw \(j\) uniformly from \(0\le j<H\), and put \(t=t_0+dj\bmod n\), with \(d\) a unit. The \(r\) reported bits are membership tests
\[
       [a_i t+b_iwt+c_i]_n\in I_i,\qquad i=1,\ldots,r,
 \tag{1}
\]
where each \(b_i\) is a unit and \(I_i\) is a prescribed cyclic interval of canonical residues. Constants and full or empty intervals can be removed. The routine receives only the public data. A proper gcd exposed while checking a unit condition is already a valid outcome.

The public replacement draws the same kind of hidden \(j\), independently draws a uniform \(z\bmod n\), and reports
\[
                  [a_it+b_i z+c_i]_n\in I_i.
 \tag{2}
\]
Coordinates in (2) share both \(t\) and \(z\); they are not replaced by independent fair bits. Each individual affine residue is nevertheless exactly uniform, conditional on \(j\), because \(b_i\) is a unit.

**Theorem.** For \(0<\varepsilon<1\), a deterministic public computation either returns a verified proper divisor of \(n\), or certifies that the law (2) is within total variation \(\varepsilon\) of (1), simultaneously for every permitted \(w\). Its bit cost, including all output cells, is
\[
 \left(1+\frac{\sqrt n}{H}\right)
       \bigl(\operatorname{poly}(r/\varepsilon)\bigr)^{O(r)}
       \operatorname{poly}(L),
 \tag{3}
\]
where \(L\) is the written input length. Once certified, one report is drawn by the public rule (2). One additional bit \(1_{u\le j<v}\) is allowed. A probability restricted to this index interval is normalized by the original \(H\), not by \(v-u\). Conditioning on that bit and renormalizing is a different contract.

No numerical \(j,t,z\) is returned. In particular the theorem does not claim a joint approximation after exposing every dither index. Nor does it allow arbitrary hard functions of \(t\) at the same cost. A full numerical index has \(H\) cells, whereas the one interval bit above has a constant-size interval decomposition.

## The short quadratic certificate

Expand a trigonometric product with frequencies \(|h_i|\le D\), and set
\[
                 A=\sum_i h_i a_i,\qquad C=\sum_i h_i b_i\pmod n.
\]
If \(C=0\bmod n\), the native and public expectations agree exactly, including after restricting \(j\) to an interval. This case is handled before taking a gcd. If \(1<\gcd(C,n)<n\), return it. Otherwise \(C\) is a unit, the public expectation vanishes, and the native geometric average has frequency \(d(A+Cw)\).

Let \(y\) be its centered representative. Then
\[
                 (y-dA)^2=(dC)^2\pmod n.
 \tag{4}
\]
Moreover \(y-dA\ne\pm dC\pmod n\), since either equality would force \(w=\pm1\). Every root of (4) other than those two public roots yields
\[
                    1<\gcd(y-dA-dC,n)<n.
 \tag{5}
\]
This holds at arbitrary odd prime powers: the two factors in (4) differ by the unit \(2dC\), so each full prime-power component belongs entirely to one sign. No squarefreeness assumption is used.

For a required Fourier error \(\eta\), list all roots of (4) on
\[
        |y|\le Y,\qquad
        Y=\min\left(\lfloor n/2\rfloor,
                        \left\lfloor\frac{n}{2H\eta}\right\rfloor\right).
 \tag{6}
\]
Discard the two global sign roots and use (5) on any other. If the list clears, every possible latent frequency has \(|y|>Y\). The geometric-series estimate gives
\[
 \left|\frac1H\sum_{j=u}^{v-1}e_n(yj)\right|
              \le\min\left(\frac{v-u}{H},\frac{n}{2H|y|}\right)
              \le\eta.
 \tag{7}
\]
When there is no index restriction and \(H\) is a multiple of \(n\), every nonzero frequency averages to zero exactly, so screening only \(y=0\) is sufficient.

For clarity the complete-list cost in (6) is explicit. Partition the signed interval into tiles of length at most \(\lfloor\sqrt n/64\rfloor\), using singletons when this is zero. Shift a tile to \(|x|\le X\le\sqrt n/128\) and let \(f(x)\) be its monic quadratic modulo \(n\). Apply integer lattice reduction to the coefficient vectors of
\[
        x^j f(x)^i n^{m-i},\qquad 0\le i\le m,\quad j=0,1,
\]
with the coefficient of \(x^k\) scaled by \(X^k\). The dimension is \(2m+2\), and the determinant is
\(n^{m(m+1)}X^{(m+1)(2m+1)}\). Taking \(m=\lceil\log_2n\rceil\) gives a nonzero reduced vector whose scaled coefficient \(\ell^1\) norm is below \(n^m\). At every modular root its polynomial value is divisible by \(n^m\) and has smaller absolute value, hence is zero as an integer. Exact integer-root extraction and direct modular checks therefore list every root in the tile. Singleton tiles are checked directly. The resulting cost is \((1+Y/\sqrt n)\operatorname{poly}(\log n)\), valid for every composite modulus. This is the monic small-root method of Don Coppersmith, [“Small Solutions to Polynomial Equations, and Low Exponent RSA Vulnerabilities,” *Journal of Cryptology* 10 (1997), 233–260](https://doi.org/10.1007/s001459900030).

The finite code checks the scaled norm certificate itself. It tries small lattice multiplicities first and increases them up to the written modulus length; it never treats a failed numerical search as a clearance.

## Hard boundaries are controlled on the public baseline

Here is a concrete smoothing choice, so that hard half intervals require no promise of distance from a boundary. Set
\[
 \delta=\frac{\varepsilon}{256r},\qquad
 D=\left\lceil\frac{2^{16}r^2}{\varepsilon^2}\right\rceil,
 \qquad M=1+4D,
 \qquad
 \eta=\min\left(\frac{\delta}{2D+1},\frac{\varepsilon}{12M^r}\right).
 \tag{8}
\]
If \(n\le8D+8\), ordinary trial division already costs a polynomial in \(r/\varepsilon\) and returns a proper factor under the mixed-root promise. Otherwise use the discrete Fejér kernel
\[
 K_D(x)=\frac1{D+1}\left|\sum_{h=0}^D e_n(hx)\right|^2.
\]
It is nonnegative, has mean one and Fourier support \([-D,D]\). With \(b=\lceil\delta n\rceil\), its normalized mass at centered distance greater than \(b\) is at most
\[
                  \tau=\frac{n}{2(D+1)b}\le\delta/2.
 \tag{9}
\]
Indeed \(K_D(x)\le n^2/[4(D+1)|x|^2]\), and the two tails are summed by \(\sum_{k>b}k^{-2}\le1/b\).

For one hard interval let \(f=K_D*1_I\), with normalized convolution. Outside the distance-\(b\) neighborhood \(B_b\) of its two boundary sites, \(|f-1_I|\le\tau\). The enlarged boundary neighborhood has \(|B_{2b}|\le8b+2\). Its convolution \(g=K_D*1_{B_{2b}}\) satisfies \(g\ge1-\tau\) on \(B_b\). Equivalently one may sandwich the interval by its enlarged and shrunken Fejér mollifications. All these polynomials have Fourier \(\ell^1\) norm at most \(2D+1\).

Screen the tuples from the preceding section. The single-feature expectation of \(g\) then differs from its public-baseline expectation by at most \(\eta(2D+1)\le\delta\). On the public baseline that expectation is exactly \(|B_{2b}|/n\), because the affine residue is uniform. Since \(n>8D+8\), this is at most \(9\delta\). Thus the unknown native probability of \(B_b\) is at most \(11\delta\). Replacing the hard bit by a Bernoulli bit with success probability \(f\) changes the native law by at most \(12\delta\) and the public law by at most \(6\delta\). These estimates use no regularity assumption on the native boundary mass.

For the full smoothed joint law, sum the Fourier coefficient norms over both outcomes of each feature. At frequency zero their absolute coefficients sum to one; at every other frequency the sum is at most two. Hence the sum over all \(2^r\) output cells of the product coefficient norms is at most \(M^r\). Each nonmatching mode has error at most \(\eta\), and the \(C=0\) modes match exactly. The total variation between the two smoothed laws is therefore at most \(\eta M^r/2\). If an index-interval bit is also returned, its two outcomes use at most three ordinary index intervals, so the same bound is at most \(3\eta M^r/2\). Combining with the two hard-boundary couplings gives
\[
       \mathrm{TV}\le18r\delta+\frac32\eta M^r<\varepsilon.
 \tag{10}
\]
This accounts for all cells without an extra exponential loss in the smoothing degree. There are \((2D+1)^r\) tuples, and (6)–(8) give exactly the cost (3). The baseline sampler itself just draws the two public integers \(j,z\) and evaluates the interval tests.

## Parity and persistent-root transcripts

For odd \(n\), canonical parity is one interval feature:
\[
 1_{[y]_n\ \mathrm{even}}
       =1_{[2^{-1}y]_n\le(n-1)/2}.
 \tag{11}
\]
Thus for any fixed public integer \(k\ge0\), the two canonical signs of \(wt\) and \(2^kwt\), or any fixed number of their affine variants with unit coefficients of \(wt\), fall under the theorem. Their public replacements retain the finite-grid correlations arising from a common \(z\). At \(H=1\), (3) has a numerical \(\sqrt n\) factor; it is not the undithered parity receiver at the target subexponential budget. On a distinct semiprime, a returned factor permits an exact one-shot completion when the specified root law is uniform on the two mixed roots. For an arbitrary fixed latent root, returning a verified factor is itself the valid exit; no unknown orientation is silently resampled.

The bound is uniform in \(w\), so it is also uniform in any posterior distribution of a persistent root. Consider \(T\) adaptive queries, each with fresh hidden dither, where future public intervals, strides and coefficients may depend on previous feature bits. Run the theorem with error \(\varepsilon/T\) at each step. A sequential coupling disagrees with the true experiment with total probability at most \(\varepsilon\), up to the first verified-factor exit. This is a finite-transcript statement, not a conditional total-variation claim after conditioning on a rare no-exit event. It does not cover reuse of the same hidden dither across successive calls.

For fixed \(r\), if \(T\), \(\varepsilon^{-1}\), and \(\sqrt n/H\) are all \(\exp(O(Q))\), then the whole computation has cost \(\exp(O(Q))\operatorname{poly}(L)\). In particular this preserves the usual quarter-exponent budget \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\). This supplies an actual dithered shared-parity experiment; it makes no claim that its simulated coarse transcript retains enough information to recover the root when no factor has been found.

## Registered finite checks

The reproducible python-flint suite compared 2,820 complete quadratic tile lists with direct integer enumeration, including repeated powers and a \(1009\cdot1013\) lattice fixture. Of these, 574 used nontrivial lattice certificates; their maximum dimension was six. It checked 104 cleared native-frequency statements, 625 exact parity conversions, and 28 small one-/two-feature experiments with offsets, negative strides and an index interval. Every reported factor was verified. A two-step adaptive persistent-root experiment had exact transcript distance \(4/77\), below its exact hybrid bound \(10/77\).

A separate public run at \(n=10007\cdot10009\) screened 2,001 modes with \(D=1000\), \(\delta=3/100\), \(\eta=10^{-7}\), and \(H=n\), clearing without a factor. Its one half-interval feature had \(a=b=2^{-1}\). The full-period shortcut screened only zero aliases. The explicit rational hard-boundary certificate was less than \(0.398\); known-field image counts independently graded both mixed roots. This uses its stated lower-cutoff parameters, not the conservative general choice (8). The general wrapper was also checked on small inputs, where its public small-input branch returned factors. Two final executions produced identical results, SHA-256 `d934114df78cfac0ce3b055065ee3ee715745aeedc322e51c7ea674f096a9064`.

Hidden roots and factors occur only in forward-law grading. The certificate and sampling interfaces receive public inputs. No finite control reveals a numerical dither, silently supplies a native root, or replaces the analytic hard-boundary proof.
