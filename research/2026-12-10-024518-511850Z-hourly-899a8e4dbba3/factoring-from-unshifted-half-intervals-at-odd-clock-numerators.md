# Factoring from unshifted half-intervals at odd clock numerators

Let \(n\ge3\) be odd, \(B=\varphi(n)\), and \(L=\lceil\log_2(2n)\rceil\). In independent trials draw a uniform unit modulo \(n\) and count a success when it equals one. Let \(W\) be the time of the \(K\)-th success. For public integers \(d,q\) with \(q\equiv1\bmod d\), let \(s=(q-1)/d\) and let \(f\) be the period-one sign taking value \(+1\) on \([0,1/2)\) and \(-1\) on \([1/2,1)\). The observation is the **single agreement bit** encoded as
\[
                      Y=f(W/d)f(sW/q).
\]
Both signs use one timestamp. Every observation starts a fresh path. The half-intervals have fixed endpoints and the instrument uses no random rotation.

**Theorem.** There is a randomized procedure that completely factors \(n\), verifies its answer, and uses \(O(L\log(2L))\) such observations in expectation and polynomial additional bit work. It may write each \(q\) adaptively, or choose the entire randomized list of periods before observing any bits in a batch. A deterministic list of periods per batch gives \(O(L^2\log(2L))\) expected observations. Every separate clock residue at \(d\) or at a written \(q\) has an exact sampler of polynomial expected bit cost. The transaction being used by the receiver is agreement on a shared timestamp. The proof uses the odd numerator in the choice of period to resolve a phase ambiguity left by one unshifted half-interval comparison. [Two mixed residues at the native waiting quota](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md)

## The sign mean at a written period

Use the same public quota at every level. Set \(d\) to the least power of two at least \(L^2\), \(M=2\lceil n^{3/2}/2\rceil\), \(R=4dM\), \(H=2d^2M^2+1\), and \(K=5^{16}[16nR(4H+1)]^8\). Write \(t=\lfloor\sqrt K/(64n)\rfloor\). At level \(1\le j\le L\), put \(m=2^j\). For any written odd \(1\le a<m\), choose \(q\equiv1\bmod d\) nearest \(K/[d(t+a/m)]\), resolving ties toward the smaller integer. This uses integer arithmetic and \(O(L)\)-bit parameters. For \(A=dq\), uniformly in \(j,a\) and all sufficiently large \(n\),
\[
          32n\sqrt K\le A\le128n\sqrt K,\qquad
          |K/A-t-a/m|\le C d^2/n^2.                                  \tag{1}
\]
Indeed \(A\) moves by at most \(d^2/2\) in rounding; the unrounded value has ratio tending uniformly to one relative to \(64n\sqrt K\). All second periods are in one interval of width \(O(n^2/d+d)\). Handle the finite initial range of \(n\) by trial division. [Period construction and guards](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#a-pair-of-clock-periods-for-each-dyadic-frequency)

Put \(T(z)=\int_0^1 f(x)f(x-z)\,dx=1-4\|z\|_{\mathbb T}\), where the norm is distance to the nearest integer. We claim that
\[
 \left|\mathbb EY-T(aB/m)\right|
 \le \tfrac18+C\bigl(d^2/n+1/d+1/q+d/(B\sqrt K)\bigr)\le\tfrac16       \tag{2}
\]
for all sufficiently large \(n\). The fast residue \([W]_d\) and the slow phase \(W/A\) are dependent. To control this dependence, write \(p_w=\Pr(W=w)\). This negative binomial mass is unimodal, since for \(w\ge K\) the ratio \(p_{w+1}/p_w=(1-1/B)w/(w-K+1)\) decreases. Its maximum is \(O(1/(B\sqrt K))\). For example Fourier inversion bounds the peak by the mean on \([-\pi,\pi]\) of \([1+4B(B-1)\sin^2(\omega/2)]^{-K/2}\). This is at most \(\exp[-cK\min(1,B^2\omega^2)]\). Integrate the Gaussian bound near zero, and absorb the exponential tail using \(B\le n\) and \(K\gg n^4\).

Divide the integers into consecutive blocks \(c,\ldots,c+d-1\) with \(d\mid c\). Replace each mass in a block by that block's average. The change in total variation is at most \((d/2)\sum_w|p_{w+1}-p_w|=d\max p_w\), by bounding the range of a block by its internal variation. Under these averaged masses write \(W=c+i\), where \(i\) is uniform on \(0,\ldots,d-1\) independently of the block. Since \(sW/q=W/d-W/A\), the two signs in a block are \(f(i/d)\) and \(f(i/d-c/A-i/A)\). Dropping \(i/A\) from the latter can change it only within \(1/q\) of a half-interval boundary. The affected fraction on the \(d\)-grid is \(O(1/q+1/d)\), including endpoints. The uniform-grid average of the resulting product differs from its circle integral \(T(c/A)\) by \(O(1/d)\) because it has at most four discontinuities. The original law has the same block masses, and \(|T(c/A)-T(W/A)|\le4/q\) everywhere in a block. Finally,
\[
 \mathbb E\|W/A-aB/m\|_{\mathbb T}
    \le \sqrt{KB(B-1)}/A+B|K/A-t-a/m|
    \le 1/32+C d^2/n .
\]
Here \(\mathbb E W=KB\) and \(tB\) is an integer. The Lipschitz constant four of \(T\) gives (2).

## Resolving the quarter-turn

Given a candidate lower prefix \(0\le b<m/2\), the two extensions \(b+\epsilon m/2\), \(\epsilon=0,1\), predict opposite signs for \(T(aB/m)\) whenever \(T(ab/m)\ne0\). Indeed \(a\) is odd and \(T(x+1/2)=-T(x)\). Start at \(j=1\) with \(b=0\).

* For \(b=0\), any odd numerator gives \(T(ab/m)=1\).
* For \(b=m/4\), keep both extensions. Both triangular predictions vanish for every odd numerator.
* Otherwise \(b>0\), and \(g=\gcd(b,m)\) satisfies \(m/g\ge8\). For the adaptive version choose the least positive inverse \(a\) of \(b/g\bmod (m/g)\). This is odd and \(T(ab/m)=1-4g/m\ge1/2\).

In the first and third cases use the sign of the empirical mean multiplied by \(\operatorname{sgn}T(ab/m)\) to choose the extension. On the true prefix the signed population mean is at least \(1/3\) in absolute value with the correct sign by (2). Hoeffding's inequality with \(C_1\log(2L)\) observations makes the error probability less than \(1/(20L)\). The quarter-turn occurs only once on any path, at \(j=v_2(B)+2\) for the true prefix if this level is reached. Before the first positive prefix there is only one path. Once a positive prefix has been chosen, all its descendants have its 2-adic valuation, including both branches at the quarter-turn. Thus there are at most two paths even on inaccurate data. A union bound on the true path suffices.

There is a nonadaptive randomized version with the same cost. For each of the \(C_2\log(2L)\) observations at each level choose its own independent uniform odd numerator before the batch. For each candidate \(b\) outside the quarter case, use the empirical mean of
\[
          {\bf1}_{\{|T(ab/m)|\ge1/2\}}\operatorname{sgn}T(ab/m)\,Y .
\]
For \(b=0\) all records qualify. Otherwise \(ab/g\bmod(m/g)\) is uniform on the odd residues. At \(m/g=8\) all qualify with equality, and at every \(m/g\ge16\) precisely half qualify by counting odd residues in the quarter-width intervals centered at \(0\) and \(1/2\) on the circle. The true signed population mean therefore has absolute value at least \(1/6\) with the correct sign. Hoeffding's inequality on the true prefix at each level gives the same batch guarantee. The stored samples may be reused by both candidate paths.

Alternatively fix the numerators \(1\) and \(2^i+1<m\), \(1\le i\le j-1\), and repeat each \(C_1\log(2L)\) times. If \(|T(b/m)|<1/2\) and \(b\ne m/4\), put \(\delta=|b/m-1/4|\). Then \(1/m\le\delta<1/8\) (the case requires \(j\ge2\)). In the increasing list choose the first \(a\) with \(a\delta\ge1/8\). Such an entry exists since the last is \(m/2+1\), and successive ratios are at most three, so \(a\delta\le3/8\). Since \(a/4\) is a quarter-turn modulo \(1/2\), this yields \(|T(ab/m)|\ge1/2\). In every resolved case select a qualifying entry using the candidate alone. This explains the deterministic menu's extra factor of \(L\).

After level \(L\), attempt verified factorization with each candidate in \([1,n)\). A true candidate is \(B\), a multiple of each prime-divisor unit group order needed in the usual random-unit squaring ladders on composite cofactors. Use direct prime and perfect-power tests and \(O(\log(2L))\) capped ladder attempts per remaining node. A true candidate then gives a complete factorization with constant probability; verify all primes and the product before accepting. Restart a batch otherwise. This also caps work on incorrect candidates and proves the expected bound. [Complete factorization from a totient multiple](native-unit-trials-and-finite-pilot-factor-recovery.md#recovering-a-period-and-factoring-the-same-input)

## The cost at a single written numerator

For either separate period \(v=d,q\), Fourier inversion gives \(\sup_z|v\Pr([W]_v=z)-1|\le v\exp[-cK\min(1,B^2/v^2)]\). With \(B\ge n/(L+1)\), (1) and \(d\ge L^2\) bound this by \(\exp(-c'L^2)\) uniformly over the menu. The exact marginal follows by the existing rare-gate construction: on a gate of probability \(2^{-\lfloor L\sqrt L\rfloor}\) factor \(n\) and evaluate a positive residual table by cyclic convolution, otherwise return a uniform residue. The table work on opening is polynomial in numerical \(n\) since \(K,v\) are, and the expected bit cost is polynomial in \(L\). [Exact separate clock laws](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#exact-separate-clock-laws)

At a fixed written \((j,a)\), the stronger full residue \([W]_A\) is exactly equivalent at expected polynomial cost to separate calibrated sine and cosine coins for \(\theta=aB/m\bmod1\), with biases \((1+\kappa\sin(2\pi\theta))/2\) and \((1+\kappa\cos(2\pi\theta))/2\) for any fixed computable calibration as in the cited theorem. To apply that theorem replace its fractional period offset by \(a/m\), put \(\xi=K/A-t-a/m\), and use (1). The wrapped-Gaussian reference is centered at \(\theta+\xi B\), and \(A(\theta+\xi B)\) is an integer modulo \(A\). The reverse first-harmonic correction has phase \(KB/A-\xi B=tB+aB/m\). All modulus, derivative and bit bounds in both directions depend on (1) and the written lengths, uniformly in \(a\). In particular these two coins supply the unshifted sign by computing it on one full residue. The single-period reverse equivalence uses the full residue; the factoring theorem above uses the menu of unshifted bits. Deriving coins for \(aB/m\) from coins for \(B/m\) by the harmonic recursion alone costs polynomial in numerical \(a+1\). [Single-level two-coin equivalence and its harmonic cost](sampling-a-mixed-clock-from-two-first-harmonic-coins.md)
