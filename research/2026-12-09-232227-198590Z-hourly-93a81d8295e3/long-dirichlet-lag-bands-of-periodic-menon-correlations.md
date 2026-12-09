# Long Dirichlet lag bands of periodic Menon correlations

Let \(n=pq\) for distinct odd primes, with a fixed promise \(p<q\le R p\). Fix positive constants \(c_0,C_0\), and supply a power of two \(M\) satisfying \(c_0n^{1/4}\le M\le C_0n^{1/4}\). This includes the informative periods of the balanced semiprime count receiver, after changing the constants with \(R\). All logarithmic precision costs below concern ordinary bit accuracy. The numerical cost in \(\epsilon^{-1}\) is explicit; no fine-accuracy oracle is assumed. [Periodic count receiver](factor-recovery-from-periodic-menon-counts-at-varying-horizons.md)

Write \(e(t)=\exp(2\pi i t)\). For the triangle \(F(c)=1-2\|c\|_M/M\), let
\[
 a_\ell=2\left|M^{-1}\sum_{d=0}^{M/2-1}e(-\ell d/M)\right|^2,
 \qquad z_{B,\ell}=1+\frac{e(\ell/M)-1}{B}.
\]
Here \(a_0=1/2\), the other even coefficients vanish, and \(\sum a_\ell=1\). If a uniform starting phase is used and the count increment over \(s\) trials is binomial of rate \(1/B\), the product of the two triangle observations has mean
\[
 K_B(s)=\sum_{\ell=0}^{M-1}a_\ell^2z_{B,\ell}^{s}.
 \tag{1}
\]
This is a stationary-phase autocorrelation. It is not an assertion that the original count starting at zero has already mixed at every queried time.

For a written frequency interval \(I=[u,v]\subseteq[0,n-1]\), put \(D_I(s)=\sum_{k=u}^{v}e(ks/n)\). Supply integers \(1\le H<J\le2H\) with \(J-1\le n/2\), and rational \(0<\epsilon\le1/4\). The complex band considered here is
\[
 T_{B}(I;H,J)=\frac1n\sum_{s=H}^{J-1}
       \overline{D_I(s)}\bigl(K_B(s)-1/4\bigr).
 \tag{2}
\]
The constant atom has been subtracted. In particular (2) is signed, even when only its real part is requested.

There is a deterministic algorithm which either finds a verified proper divisor of \(n\), or certifies
\[
       |T_{p-1}(I;H,J)|\le\epsilon,
       \qquad |T_{q-1}(I;H,J)|\le\epsilon.                 \tag{3}
\]
Set \(K_\epsilon=\lceil C\epsilon^{-1/3}\rceil\), for a sufficiently large absolute constant. The bit work is at most
\[
 \left(K_\epsilon+
       \frac{n}{\epsilon H}(1+\log K_\epsilon)\right)
       \operatorname{poly}_{R,c_0,C_0}
                  \bigl(\log(2n)+\log(2/\epsilon)\bigr).             \tag{4}
\]
When a factor is found, the values for both proper grids can instead be returned to additive error \(\epsilon\) within this bound. Thus zero on the certificate branch gives an actual additive approximation, for either prescribed smaller/larger role or their fair average. It does not return a count path or a hidden grid label on that branch.

If \(Q=(\log n)^{1/4}(\log\log(3n))^{3/4}\), both \(n/H\) and \(\epsilon^{-1}\) may be \(\exp(O(Q))\) in (4). This is an acquired quarter-budget operation on these long bands. It does not cover all lag bands at that budget.

## Removing the numerical harmonic inventory

For \(0<|\ell|\le M/2\), using signed representatives and \(\sin(\pi|\ell|/M)\ge2|\ell|/M\),
\[
       a_\ell\le\frac1{2\ell^2},\qquad
       a_\ell^2\le\frac1{4\ell^4}.
\]
Also \(|D_I(s)|\le1/|\sin(\pi s/n)|\le n/(2s)\) for the nonzero lags in (2). Consequently
\[
 \frac1n\sum_{s=H}^{J-1}|D_I(s)|\le\frac12,
 \qquad
 \left|T_B-\sum_{0<|\ell|\le K_\epsilon}a_\ell^2T_{B,\ell}\right|
       \le C_1K_\epsilon^{-3},                             \tag{5}
\]
where \(T_{B,\ell}=n^{-1}\sum_s\overline{D_I(s)}z_{B,\ell}^s\). Terms whose coefficients vanish need not be included. Choose the constant in \(K_\epsilon\) to make the last error at most \(\epsilon/4\).

If \(M<16K_\epsilon\), factor directly by a complete factorial-block search through \(\sqrt n\), at cost \(n^{1/4}\operatorname{poly}(\log n)=O(K_\epsilon\operatorname{poly}(\log n))\) under the period promise. Hence the remaining proof assumes \(M\ge16K_\epsilon\). This also removes the exceptional Nyquist angle from the retained harmonics. Bounded inputs are treated directly. [Complete bounded-prime searches](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

## An addressed endpoint bound

The geometric formula for the interval mask is
\[
 \overline{D_I(s)}=
   \frac{e(-us/n)-e(-(v+1)s/n)}{1-e(-s/n)}.
\]
On the interval \([H,J)\), the sequence \(w_s=[n(1-e(-s/n))]^{-1}\) has maximum modulus \(O(1/H)\) and total variation \(O(1/H)\). The latter follows by integrating its derivative, of magnitude \(O(s^{-2})\), between consecutive sites. For \(|z|\le1\), every partial geometric sum of \((ze(-c/n))^s\) has modulus at most \(2/|1-ze(-c/n)|\). Summation by parts therefore gives
\[
 |T_{B,\ell}|\le\frac{C_2}{H}
   \left(\frac1{|1-z_{B,\ell}e(-u/n)|}
        +\frac1{|1-z_{B,\ell}e(-(v+1)/n)|}\right).           \tag{6}
\]
No frequency interval is enumerated in this bound. The endpoint \(v+1=n\) is the same angle as zero.

Let \(\theta_\ell(B)=\arg z_{B,\ell}/(2\pi)\), represented near zero with the sign of \(\ell\). For any \(0\le r\le1\), the distance from one to \(r e(x)\) is bounded below by an absolute constant times \(\|x\|\). Choose \(\Delta=C_3/(\epsilon H)\), with \(C_3\) sufficiently large. If neither endpoint is within circular distance \(\Delta\) of any retained \(\theta_\ell(B)\), (6), \(\sum a_\ell^2\le1\), and (5) imply \(|T_B|\le\epsilon\). The algorithm therefore searches only these endpoint neighborhoods. If \(\Delta\ge1/16\), direct factoring already fits (4), since then \(H=O(\epsilon^{-1})\).

## Converting every possible endpoint exception into a small-divisor window

Both possible \(B\)'s lie in a public interval between fixed \(R\)-dependent multiples of \(\sqrt n\). For a retained positive harmonic, put \(t=2\pi\ell/M\). Direct differentiation gives
\[
 \theta_\ell'(B)=
 -\frac{\sin t}{2\pi\bigl((B-1+\cos t)^2+\sin^2t\bigr)}.
 \tag{7}
\]
The negative harmonics are its conjugates. Since \(|\ell|\le K_\epsilon\le M/16\), the magnitude in (7) is bounded above and below by fixed \(R\)-dependent multiples of \(|\ell|/(Mn)\). Each endpoint's inverse neighborhood is thus empty or an interval of \(B\)-length at most
\[
                  C_R\frac{nM}{\epsilon H|\ell|}.          \tag{8}
\]
Circular wrapping creates at most a constant number of intervals. They can be enclosed by monotone bisection using trigonometric interval evaluations. Expanding the angle radius and the resulting integer intervals by fixed factors and two integer units avoids any need to decide an exact boundary equality. Precision \(O(\log n+\log(2/\epsilon))\) suffices, because the inverse derivative in (7) has polynomially many bits. This expansion changes only the constants in (8).

Add one to each interval to obtain candidate prime intervals. Split at \(\sqrt n\). Above that point keep the interval; below it take its reciprocal image \(x\mapsto n/x\), enclosing endpoints outwards. This produces candidate intervals for the larger factor \(q\), with width increased by at most a fixed \(R\)-dependent factor. In all cases \(\sqrt n\le q\le\sqrt{Rn}\).

Use consecutive overlapping centers with width a sufficiently small fixed multiple of \(n^{1/4}\). The linear-polynomial approximate-divisor lattice lemma lists a factor whenever \(q\) lies in one such window. Its dimension, bit lengths, and work per attempted window are polynomial in \(\log n\), and all returned divisors are checked. A failed complete list of these calls certifies that no actual prime was in the covered intervals. [Explicit approximate-divisor completion proof](semiprime-factorization-from-constant-accuracy-long-window-densities.md#completing-the-approximate-divisor)

By (8) and \(M\le C_0n^{1/4}\), the number of attempted windows, summed over both endpoints and the retained harmonics, is
\[
 O_{R,C_0}\left(K_\epsilon+
              \frac{n}{\epsilon H}\sum_{\ell=1}^{K_\epsilon}\frac1\ell
        \right).
\]
If all attempts fail, neither true proper grid has an endpoint exception. This proves (3) and (4). The search uses no unprovided local orders, prime labels, or count normalizers.

## Computing the band once factors are known

For a retained harmonic, interchange the two finite sums exactly:
\[
 T_{B,\ell}=\frac1n\sum_{k=u}^{v}
       \frac{(z_{B,\ell}e(-k/n))^H-
             (z_{B,\ell}e(-k/n))^J}
            {1-z_{B,\ell}e(-k/n)}.                       \tag{9}
\]
This is a low-degree rational trace with a linear carrier and two binary harmonics; it is not a loop over the numerical frequency interval. The damping is explicitly guarded. For \(B\ge2\),
\[
 1-|z_{B,\ell}|\ge c\frac{\ell^2}{BM^2}>0.              \tag{10}
\]
Indeed \(1-|z|^2=2B^{-1}(1-B^{-1})(1-\cos(2\pi\ell/M))\), and division by \(1+|z|\le2\) proves the estimate. The inverse of the right side has only \(O(\log n)\) bits in the stated range.

To fit the actual rational-input trace contract, approximate \(z\) by a Gaussian rational within the smaller of one quarter of the certified damping bound and \(c\epsilon/(K_\epsilon n^2)\). Its modulus is then still bounded strictly below one by a fixed fraction of (10), so every denominator in (9) has that supplied guard. The original polynomial expression for \(T_{B,\ell}\) has derivative bounded by \(O(n^2)\) throughout the unit disk; the displayed approximation therefore changes the final truncated band by at most its allotted error. Approximate the coefficients \(a_\ell^2\) with the same total error budget.

Compute the scalar powers \(z^H,z^J\) by rounded binary powering, with \(O(\log n)\) extra guard bits. Intermediate moduli can be enclosed by one; a power may be clipped to zero only when its certified magnitude is below its allotted error times the denominator guard. Put the powers of the unit-circle variable into separate affine angle axes \(e_n(-Hk)\), \(e_n(-Jk)\). The denominator \(1-z e_n(-k)\) has numerical degree one. Thus the existing pole-panel and affine-lattice trace theorem applies with a fixed number of axes and with ordinary bit guards, giving (9) to its allotted absolute error in polynomial bit work. Charging the \(O(K_\epsilon)\) retained harmonics proves the stated known-factor evaluation bound. [Actual rational-trace contract and binary harmonic axes](affine-orbit-traces-of-products-of-rational-phases.md)

Multiplication by \(1-s/n\) or \(s/n\) preserves the \(O(1/H)\) variation bound used in (6). Differentiating the finite geometric sum for evaluation only introduces a square of the same guarded denominator, with coefficients of \(O(\log n)\) bits. Reversing \(s\) handles \(K_B(n-s)\) on the same written band. Hence the usual real folded energy version has the same bound, with adjusted constants.

## What the band does and does not compare

This theorem preserves the addressed frequency interval and prices a whole long band. It is not a normalized frequency sampler. A lag band supported away from zero has frequency sum zero. Its nonzero real transform therefore has both signs; its successive prefix increments need not be nonnegative. More concretely, (6) makes the band small both when a true frequency lies well inside a prefix and when it lies well outside. The certificate zero cannot distinguish those two cases. The contribution needed for that distinction remains in shorter lags.

For \(H\) of order \(BM\), which is \(n^{3/4}\) at the balanced informative scale, (8) can have width of order \(\sqrt n\), requiring numerical \(n^{1/4}\) approximate-divisor windows. Neither the known-factor formula (9) nor a bound on cancellation removes this inventory. A simultaneous contraction over many endpoints, or a positive prefix source including the shorter lags, is a separate operation. No all-input \(L[1/4,O(1)]\) factoring algorithm follows from the long-band contractor alone.

The endpoint inverse-window construction and its scope were checked in paired discussion.
