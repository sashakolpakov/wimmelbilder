# Counts and positive-site sampling around the midpoint of a semiprime

Let \(n=pq\) with distinct odd primes \(p<q\), and suppose \(q/p\le R\) for a fixed public rational \(1<R<2\). Write \(B_n(u)=[n\mid\binom{2u}{u}]\). On a public interval about \(n/2\), reflection pairs two sites of which exactly one is positive unless their distance is divisible by \(q\). This gives an exact normalized sampler for the unsigned distance of a uniform positive site. At distances below \(\sqrt n\) it also gives the positive site itself.

## Certifying the interval

Fix a positive integer \(K\). Test the \(K\) integers starting at \(\lceil\sqrt n\rceil\) for whether \(t^2-n\) is a square. A successful test at \(t=(p+q)/2\) gives the factors by addition and subtraction of the square root. Check all candidate factors by division. If no factor is found, write \(g=q-p\). Then \((p+q)/2\ge\lceil\sqrt n\rceil+K\), and
\[
   g^2=4\left(\left(\frac{p+q}{2}\right)^2-n\right)\ge 8K\sqrt n .
\]
Compute the integer
\[
   D=\left\lfloor\min\left\{\frac{(2/R-1)n}{2},\,
                              n^{3/4}\sqrt{K/R}\right\}\right\rfloor .
\]
Powers and integer comparisons compute this floor exactly. The scan and the interval calculation take \((1+K)\operatorname{poly}(\log n+\log(1+K))\) bit operations.

Every integer \(u\) with \(|2u-n|\le D\) satisfies
\[
                 p^2<2u<\min(2p^2,q^2).
\]
Indeed \(n-p^2=pg\ge n^{3/4}\sqrt{8K/R}\), and \(q^2-n=qg\ge pg\). The other margin satisfies \(2p^2-n\ge(2/R-1)n\). In this interval the second base-\(p\) position contributes a carry when doubling, because \(p^2/2<u<p^2\). Only the first position can contribute at \(q\). The factorial valuation formula thus gives
\[
                    B_n(u)=[\,u\bmod q\ge(q+1)/2\,].
\]
Already \(K=1\) certifies \(D\gg_R n^{3/4}\) for sufficiently large inputs or finds a factor. [Carry thresholds in ordinary windows](semiprime-factorization-from-constant-accuracy-long-window-densities.md)

## Reflection, orientation and counts

On the certified interval, let \(d\) be a positive odd integer at most \(D\), and put \(u_\pm=(n\pm d)/2\). Since \(u_-\equiv-u_+\pmod q\), the two lowest-digit tests give
\[
                   B_n(u_+)+B_n(u_-)=1-[q\mid d].
\]
In fact, writing \(b=d\bmod 2q\) with \(0\le b<2q\), we have \(B_n(u_+)=1\) exactly for \(1\le b\le q-2\). To see this, reduce \(2u_+=n+d\) modulo \(2q\), using \(n\equiv q\pmod{2q}\). For \(q+2\le b\le 2q-1\) the positive member is \(u_-\). At \(b=q\) both sites are negative. Only odd values of \(b\) occur.

For an even length \(H=2h\ge2\) with \(H-1\le D\), the ordinary centered interval
\[
          I_h=[(n+1)/2-h,\,(n+1)/2+h)
\]
contains precisely the pairs of distances \(d=1,3,\ldots,H-1\). Its exact positive count is
\[
    h-\#\{d\le H-1 : d\text{ odd},\ q\mid d\}
        = h-\left\lfloor\frac{H-1+q}{2q}\right\rfloor .
\]
Thus the integer \(h\) is a factor-free estimate with absolute count error at most \(H/(2\sqrt n)+1/2\). In particular windows of length \(\asymp_R n^{3/4}\) in this interval admit absolute error \(O_R(n^{1/4})\). For \(H-1<\sqrt n\) the estimate is exact.

## Sampling the reported site

Draw \(d\) uniformly from \(1,3,\ldots,H-1\). If \(\gcd(d,n)=1\), accept \(d\). Otherwise this gcd supplies a proper factor, since \(0<d\le D<n\). Identify \(q\) from the resulting factors and accept the proposal exactly if \(q\nmid d\). Repeat to acceptance. Every admissible distance has one positive site, so this is exactly the law of \(|2u-n|\) for \(u\) uniform among the positive sites of \(I_h\). The first forbidden distance, if present, is at least three, and successive forbidden distances differ by \(2q\). At least half the proposals are accepted, giving polynomial expected work in \(\log n\) after the initial scan. Stored factors, if discovered, can also resolve the orientation.

If the initial scan finds the factors, centered-window sampling is also efficient even if its lower gate would have failed. The bound on \(D\) from \(2p^2-n\) still guarantees the second \(p\)-carry on the right half. As odd \(d\) increases from one, the lowest \(q\)-carry is present on the first \((q-1)/2\) sites of each period of \(q\) sites. Every initial part of this sequence has at least its full-period fraction \((q-1)/(2q)\) of positive sites. Thus at least \((q-1)/(4q)\ge1/5\) of all sites in \(I_h\) are positive. Uniform site proposals with exact factorial valuation tests give an actual positive-site draw in at most five expected trials, which may also be folded. With the factors one can count any of these windows exactly by splitting at changes of the two second-position carries and counting the required low residues on each piece. [Fixed-dimensional counting on a balanced window](coarse-window-averages-of-two-low-binomial-carries.md)

For \(H-1<\sqrt n\), every possible \(d\) is smaller than \(q\). For sufficiently large \(n\) depending on \(R\), this short range needs no Fermat scan, since \(pg\ge2p>\sqrt n\), \(qg>\sqrt n\), and \(2p^2-n\ge(2/R-1)n>\sqrt n\) certify the same gates directly. Output \((n+d)/2\) for a uniform odd \(d\) in the range. This samples the actual positive address exactly because the right half of the interval is positive and the left half negative. Intersecting any ordinary subwindow with this right half also gives its exact count and a uniform positive-site draw when nonempty.

The orientation can carry factor information at larger distances. For sufficiently large inputs the certified band includes \(\sqrt{Rn}+2\). Choose a public odd endpoint \(d_0\) with \(\sqrt{Rn}\le d_0<2\sqrt n\). For all positive odd \(d\le d_0\), the upper member is positive exactly when \(d<q\), since \(q\le\sqrt{Rn}\) and \(d_0<2q\). Exact chosen-distance queries for this bit would locate the first failure at \(q\) by bisection. The unsigned sampler above uses only the computable pair sum on the certified centered window. [Passive window counts at other starts and scales](passive-single-window-counts-for-semiprime-binomial-divisibility.md)

## Factoring from one more accurate centered count

Take \(K=1\). If its test does not split \(n\), use the largest even \(H\le D+1\). This single choice is public and \(H\asymp_R n^{3/4}\) for sufficiently large \(n\). Suppose a reading \(\widetilde C\) of the positive count on \(I_{H/2}\) has absolute error at most a given \(E=\operatorname{poly}(\log n)\). The exact deficit differs from \(H/(2q)\) by at most one, by the floor formula. Hence \(b=H/2-\widetilde C\) differs from \(H/(2q)\) by at most \(E+1\). For sufficiently large \(n\) this puts \(b\ge H/(4q)>0\), giving
\[
              \left|\frac{H}{2b}-q\right|
                  \le \frac{4q^2(E+1)}{H}
                  \le \frac{4Rn(E+1)}{H}.
\]
The public interval on the right has radius \(O_R(n^{1/4}(E+1))\). Cover it by \(O_R(1+E)\) tiles of radius \(\lfloor n^{1/4}/32\rfloor\). The linear approximate-divisor lattice lists the larger divisor on its tile in polynomial bit work since \(q\ge\sqrt n\); verify candidates by division. Thus one sufficiently accurate count on this fixed window recovers the factors. The estimate \(H/2\) from reflection has only the coarser count error bound proved above. [Linear divisor listing](semiprime-factorization-from-constant-accuracy-long-window-densities.md)
