# Two small residues on a conditioned geometric window

For odd \(n\ge3\) put \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), and \(\rho=1-1/B\). Let \(X=G-B\) for a positive geometric wait of mean \(B\), and \(U=[X]_n\), with least nonnegative representatives. Fix \(r\ge1,\ m\ge2\), with \(\gcd(n,m)=1\). A call selects \(w\) consecutive first residues and returns one fresh pair
\[
                        (A,Y)=([U]_r,[X-B]_m)\mid U\in I .
\]
In an ordinary window \(I=[t,t+w-1]\subset[0,n-1]\), the following alternatives hold.

* If \(\gcd(r,m)=1\) and \(rm\mid w\), the joint record has an exact sampler in expected \(\operatorname{poly}(r,m,L)\) bit work, uniformly in the binary width.
* If \(\gcd(r,m)>1\), caller-selected windows of this width yield verified complete factorization using \(O(m^2 L\log(2L))\) records in expectation. If \(\gcd(r,m)=1\) and \(rm\nmid w\), the corresponding bound is \(O(r^2m^4w^2 L\log(2L))\). Arithmetic in both receivers is polynomial in \(r,m,w,L\). Thus at fixed numerical \(r,m,w\) these are polynomial-cost reductions. At a growing width the arithmetic can depend on its numerical value even in the common-divisor case.

The second coordinate alone has a divisible-width sampler at \(m\mid w\). A shared divisor of the two output moduli can restore a threshold signal even at widths divisible by both. For example at \(r=m=2\), subtracting the two returned parity bits cancels the parity of the unknown site. The canonical seam of a cyclic window can give an additional observable, treated below. [Second coordinate alone](hidden-first-residue-windows-at-a-fixed-output-modulus.md) · [Parity at a prescribed first residue](factoring-from-parity-conditioned-on-a-first-residue.md)

## A joint character across the threshold

Write \(\tau=n-B,\ q(u)={\bf1}_{\{u>\tau\}},\ z(u)=[u+B-1]_n\), and \(e(x)=\exp(2\pi i x),\ e_m(x)=e(x/m)\). Site weights are proportional to \(\rho^{z(u)}\). Conditional on \(u\),
\[
     Y=[u-B-nq(u)+nT]_m,\qquad
     \Pr(T=k)=(1-\rho^n)(\rho^n)^k \quad(k\ge0).
\]
Here \(T\) is independent of the site, also after window conditioning. To sample it without \(B\), draw independent centered waits until their difference \(D\) is nonnegative, then take \(T=\lfloor D/n\rfloor\). [Exact geometric translation](factoring-from-parity-conditioned-on-a-first-residue.md#an-exact-translation-of-a-geometric-draw)

On a window wholly on either side, \(q(u)=q\) is constant. For integers \(h,\ell\) put \(\alpha=h/r+\ell/m\). The bounded score \(e(hA/r+\ell Y/m-\alpha t)\) has mean \(V e_m(-\ell n q)\), where
\[
 V=e_m(-\ell B)\,\frac{1-\rho^n}{1-\rho^n e_m(\ell n)}
       \frac{\sum_{j=0}^{w-1}\rho^j e(\alpha j)}
            {\sum_{j=0}^{w-1}\rho^j}.
\]
The middle factor has magnitude at least \((1-e^{-1})/(1+e^{-1})>2/5\).

If \(d=\gcd(r,m)>1\), use \(h=-r/d,\ \ell=m/d\). Then \(\alpha=0\), the last ratio is one, and the distance between the two means is at least \(8/(5d)\), since \(n\) is coprime to \(d\). If \(d=1\), write \(R=rm\) and choose \(hm+\ell r=1\) by Bézout. Now \(\ell\) is a unit modulo \(m\), and \(\alpha=1/R\). If \(R\nmid w\), then \(|1-e(w/R)|\ge4/R\). In the geometric-series formula use \(|1-sz|\ge |1-z|/2\) for \(0\le s\le1,\ |z|=1\), and \(|1-\rho e(\alpha)|\le2\). The normalized last ratio has magnitude at least \(1/(Rw)\). The two means are separated by at least \(8/(5mRw)\).

For calibration, apply the streamed factor-or-exclusion test to possible totients in \([n-w+1,n]\cap[2,n-1]\). Within expected \(O(w\operatorname{poly}(L))\) bit work it either gives complete factors or certifies that \(\tau\ge w\). In the latter case the window starting at zero gives a left-side reference, including the unknown rotation involving \(B\). Estimate both coordinates of its mean and of each subsequent window mean to less than one tenth of the guaranteed separation (in Euclidean norm). Hoeffding's bound gives the stated record counts, allowing failure \(O(1/L)\) per estimate with a sufficiently small absolute constant. The right reference is the left one times the known \(e_m(-\ell n)\). Classify by the nearer prediction. While the bracket for \(\tau\) has length greater than \(4w\), query a middle width-\(w\) window. A left prediction keeps sites from its first site onward, and a right prediction keeps sites through its next-to-last site. Either update retains a crossing threshold. Bound all \(O(L)\) failures on the correct search path. A final \(O(w)\)-site bracket gives a list of possible positive even totients. Use the same streamed test, verify factors, and start a fresh batch on exclusion. These tests have bounded expected cost on every transcript; their certificates exclude every totient in the tested list. [Streamed factor-or-exclusion test](sampling-raw-parity-on-even-first-residue-windows.md#certifying-a-noncrossing-window)

## Exact acquisition at coprime moduli and divisible widths

Assume \(R=rm,\ \gcd(r,m)=1,\ R\mid w\). Draw \(T\) first and hold it. On any segment with consecutive canonical sites and constant \(q\), each label \((a,y)\) occurs exactly once per \(R\) sites by the Chinese remainder theorem. Its count discrepancy from length divided by \(R\) on any prefix is at most one. Summation by parts against the decreasing site weights \(\rho^{z(u)}\) bounds the weighted discrepancy by one per segment. Splitting at the threshold and, if present, the canonical seam uses at most three segments. Thus, writing \(p_{a,y}\) for the conditional label probability at this \(T\),
\[
            |Rp_{a,y}-1|\le 3R P_L/w,\qquad
            P_L=(4L)^{300}\ge\rho^{-n}.
\]
The underlying denominator is at least \(w\rho^{n-1}\). The effective bound on \(P_L\) follows by bounding the Euler product for \(n/B\) through \(L\) against \(\zeta(1+1/\log L)\). [Elementary uniform totient bound](returned-first-residues-in-broad-parity-windows.md#the-distribution-within-a-window)

On a noncrossing ordinary window the exponents \(z\) form one consecutive run; crossing means the transition \(\tau\to\tau+1\) occurs inside the window. With weights replaced by equal weights, the label probabilities on this run are \(1/R\). The following estimate also handles a canonical seam. In cyclic order let \(a_j=\rho^j/\sum_{i=0}^{w-1}\rho^i\), \(0\le j<w\). This is the true normalized weight on any noncrossing run. Its variation \(a_0-a_{w-1}\le1/B\), and \(1/w\) lies between its extremes. Let \(p^0_{a,y}\) be the equal-weight label probability. Subtract the constant \(1/R\) from the label indicator before summing against \(a_j-1/w\), whose total is zero. The resulting indicator discrepancies have prefix sums of magnitude at most two over at most two canonical segments. Summation by parts therefore gives \(|p_{a,y}-p^0_{a,y}|\le4/B\). In an ordinary window \(p^0_{a,y}=1/R\) regardless of the unknown side.

For a cyclic window crossing the public seam \(n-1\to0\), a noncrossing exponent run uses \(q=1\) on its high sites and \(q=0\) on its low sites. If \(B\bmod m\) is supplied, compute \(p^0_{a,y}\) from the two public arithmetic-progression counts and the held \(T\), using these side assignments provisionally. Then \(|Rp^0_{a,y}-1|\le2R/w\) even if the true window crosses the threshold. If instead \(r\mid n\), the canonical jump preserves the ordinary step modulo \(r\), and \(Y=[1+z-2B+nT]_m\) steps continuously across that seam in a noncrossing run. All \(R\) labels then occur equally often in the flat run, so use \(p^0_{a,y}=1/R\) without any supplied residue.

Here is the common implementation for all these cases. Let \(\beta=n/(L+1)\le B\). With \(T\) held fixed, propose a uniform label and compare an independent uniform real \(Z\in[0,R)\) to \(Rp_{a,y}\), accepting below it. Use baseline \(c=Rp^0_{a,y}\), broad guard \(g=5RP_L/w\), and narrow guard \(s=4R/\beta\). Outside \(|Z-c|\le g\), the baseline comparison is exact. In the unresolved part of \(|Z-c|\le s\), factor by trial division and finish the comparison. In the remainder of the broad strip, either factor or certify the window noncrossing by testing all candidates \(n-u\in[2,n-1]\) for the first \(w-1\) sites in cyclic order. A certificate makes the baseline comparison exact here. On finding factors, split into the at most three segments and sum the appropriate geometric progressions of ratio \(\rho^R\) and their normalizing sums. All nonzero geometric denominators are at least \(1/B\); the window denominator is at least \(w/P_L\). Binary powering and lazy comparison of the held uniform threshold thus cost polynomially many bits in expectation, also within any nonempty guard strip, whose rational endpoints have polynomial bit length.

The trial-division branch has probability at most \(2s/R\) per proposal, and the list test costs \(O(w\operatorname{poly}(L))\) on a branch of probability at most \(2g/R\). Both charges are polynomial in \(r,m,L\). The per-proposal acceptance is exactly \(1/R\) for each held \(T\); repeat with fresh labels and uniforms until acceptance. The accepted joint law is correct for that \(T\), and integrating it gives the desired observation. With complete factors, the finite-progression calculation also samples every other width or modulus pair by using the compatible congruence class modulo \(\operatorname{lcm}(r,m)\) on each segment (an inconsistent pair contributes zero).

## What an extra canonical seam can disclose

Suppose \(r\nmid n,\ \gcd(r,m)=1,\ R\mid w\), and cyclic as well as ordinary width-\(w\) windows are available. These records determine \(B\bmod m\) with bounded error and polynomial work in \(r,m,w,L\). This measures the extra residue used in the cyclic sampler above. In particular, for \(m=2\) that residue is already zero on every odd input.

First factor or exclude \(\tau<w\) as in calibration. With \(\tau\ge w\), compare \([0,w-1]\) to \((n-1,0,\ldots,w-2)\). In both windows use \(j=0,\ldots,w-1\) in their displayed order. The normalized \(j\)-weights are identical and proportional to \(\rho^j\). Take \(h\) with \(|e_r(hn)-1|\ge\sqrt3\); such an \(h\) exists in every nontrivial group of roots of unity, by choosing a point nearest \(-1\). On each record take \(e_r(hA)e_m(Y)\). Multiply the cyclic score by \(e_r(h)e_m(1)\). At \(j\ge1\) the aligned cyclic character now equals the ordinary character for the same \(j,T\). At \(j=0\) it gains the single factor \(e_r(hn)\). Hence the difference of means is exactly
\[
  e_m(-B)\,\mathbb E e_m(nT)\,(e_r(hn)-1)
                    \frac{1-\rho}{1-\rho^w}.
\]
The last factor is positive and at least \(1/w\). The expectation involving \(T\) is independently estimable by the paid geometric translation above, and has magnitude greater than \(2/5\). Thus, after removing the known and separately calibrated directions, the nearest \(m\)-th root recovers \(B\bmod m\). Estimating the two means to \(c/(mw)\) and the \(T\)-mean to \(c/m\), for a sufficiently small absolute \(c>0\), takes \(O(m^2w^2\log(2L))\) records and gives failure probability at most \(1/(20L)\). The case where the initial test factors \(n\) computes the residue directly. The receiver does not require a primality pattern for \(n\); its conclusion here is the residue. The canonical-seam comparison was independently identified in discussion with the even-window parity author, who supplied the exact two-window subtraction.
