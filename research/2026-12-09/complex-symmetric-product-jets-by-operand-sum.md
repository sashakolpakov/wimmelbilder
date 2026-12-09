# Complex derivatives of the symmetric product sum on a vertical strip

Let \(N\ge4,\ L=\operatorname{bitlen}(N)\), and let \(\Omega\) contain the ordered integer pairs \(2\le x,y<N\) with \(xy\ge N\). Write \(s=x+y,\ d=x-y,\ q_z=s^2-zd^2\). Given a binary integer \(E\ge\sqrt N\), a nonnegative integer \(j\), and rational \(t,v\) with \(0\le t<1\), put \(z=t+iv,\ K=E+j\). The requested complex number is
\[
 G^{(j)}(z)=(4N)^E(E)_j\sum_\Omega d^{2j}q_z^{-K},
 \qquad d^0=1 ,
\]
where \((E)_j\) is the rising factorial. Each base of a reciprocal power satisfies \(\Re q_z=q_t>0\). For \(b\ge1\) the deterministic algorithm below returns a complex value in binary scientific notation with absolute error at most \(2^{-b}G^{(j)}(t)\). The cost per retained operand sum is polynomial in \(b,L,j,\log(E+1)\) and the **encoding lengths** of \(t,v\), uniformly over all imaginary frequencies. The positive real-axis derivative sets the accuracy scale even when the complex sum undergoes cancellation.

Use the real algorithm's reference word, line interval and direct-enumeration branch with \(b+6\) accuracy bits. Write \(\Lambda=(2j+2)L+b+11\). When \(\Lambda/K\le1/2\) and \(N\ge64\), its number of lines is
\[
 O\!\left(1+\frac{N^{-1/4}+\sqrt N\,\Lambda/K}{1-t}\right).
\]
Indeed \(|q_z|\ge q_t>0\) word by word, so the positive real bound for discarded lines also bounds their complex contribution in modulus. If \(\Lambda/K>1/2\), direct summation costs at most \(N^2\le K^4<(2\Lambda)^4\) sites. Small \(N\) is handled directly. At \(E=100NL,\ j=0,1,\ b=\operatorname{poly}(L)\), the work fits \(\exp(O(Q_N))\) for \(1-t\ge N^{-1/4}\exp(-O(Q_N))\) with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), provided the parameter encodings fit that budget. [Real line inventory and reference word](summing-low-symmetric-product-jets-by-operand-sum.md)

## Two exact cuts on a line

Put \(B=16(b+2L+12)\). If \(K<1024B\), enumerate all of \(\Omega\) using \(N^2\le K^4\). Otherwise find the legal integer \(x\) interval on each retained line by enforcing the box and \(d^2\le s^2-4N\), with \(d=2x-s\). Put \(r=d^2/s^2\). A site's complex weight divided in modulus by its real weight, before applying the common polynomial mark, is
\[
 \left(1+\frac{v^2r^2}{(1-tr)^2}\right)^{-K/2}.
\]
Keep only sites with \(Kv^2r^2\le B(1-tr)^2\). This is an initial interval in \(|d|\), since \(r/(1-tr)\) increases. Each removed site's modulus is at most \((1+B/K)^{-K/2}\le e^{-B/4}\) times its own real weight. The same inequality holds after marking.

Skip empty lines, and let \(R\) be the maximum surviving \(r\) otherwise. Let \(d_*=\max |d|\) on these survivors and \(q_*=s^2(1-tR)\). An endpoint has positive real marked weight \(M_s=d_*^{2j}q_*^{-K}\) unless \(d_*=0,\ j>0\), in which case the survivors contribute zero. Keep the band
\[
                         Kt(R-r)\le B(1-tR).
\]
The ratio \(q_t(d)/q_*=1+t(R-r)/(1-tR)\) shows that the second cut removes total modulus at most \(N e^{-B/2} M_s\), since \(d^{2j}\le d_*^{2j}\). The endpoint survives. Both cuts use rational comparisons and binary searches on the two sign halves of \(d\), with \(O(L)\) tests per boundary. Assign \(d=0\) only once. The remaining words form at most two contiguous integer intervals in \(x\).

## One Taylor polynomial and a quadratic phase

Let \(\Delta=R-\min r\) on the band. If \(\Delta=0\) there are at most two words, evaluated directly. Otherwise put \(X=(R-r)/\Delta\in[0,1]\) and \(a=z\Delta/(1-zR)\). Then
\[
 q_z^{-K}=[s^2(1-zR)]^{-K}(1+aX)^{-K}.
\]
The two cuts give \(Kt\Delta/(1-tR)\le B\) and \(Kv^2R^2/(1-tR)^2\le B\). Using \(\Delta\le R\) and
\(\Re(z/(1-zR))=[t(1-tR)-v^2R]/|1-zR|^2\), we get
\[
        K|\Re a|\le 2B,\qquad K|a|^2\le B+B^2/K,\qquad |a|<1/16 .
\]
Extract the phase \(\exp(-iK\Im(a)X)\). The remaining analytic function is
\[
             P(X)=(1+aX)^{-K}\exp(iK\Im(a)X).
\]
On \(|X|\le2\), the logarithm vanishing at zero has linear term \(-K\Re(a)X\), and the absolute sum of higher terms is at most \(4K|a|^2/(1-2|a|)\). Thus \(|P|\le e^{12B}\) on the disk. Cauchy's estimate bounds the uniform degree-\(m\) Taylor truncation error on \([0,1]\) by \(e^{12B}2^{-m}\). Take \(m=18B+b+2L+16\). Coefficients come from the truncated negative-binomial and exponential series with rational complex coefficients. If \(A\) clears the denominators of \(\Re a,\Im a\), the coefficients through order \(m\) have common denominator dividing \(m!A^m\). The binomials and convolutions have bit lengths polynomial in \(m,\log(K+1)\) and the written data.

Multiply the Taylor polynomial by \((d/d_*)^{2j}\), where \(d_*>0\) in this branch. Its absolute error on the band stays within the same bound. The common prefactor \(d_*^{2j}[s^2(1-zR)]^{-K}\) has modulus at most \(M_s\). On each interval the remaining phase is the exponential of \(i\) times a rational quadratic in the physical integer \(x\), since \(X=(R-(2x-s)^2/s^2)/\Delta\). Shift the interval to \(0,\ldots,n\). For \(n>0\) convert the polynomial mark to powers of \(k/n\) in the shifted index \(k\). This costs polynomial bit work since the numerical degree is at most \(2m+2j\) and the substitutions have polynomial bit length. Handle \(n=0\) directly.

Hiary's Theorem 1.1 computes each such normalized polynomial moment with a quadratic phase in bit work polynomial in its numerical degree, \(\log(n+1)\) and the requested accuracy bits. Convert radians to turns using a rational approximation to \(1/(2\pi)\), charging the bit lengths of the quadratic coefficients before reduction modulo one. If \(C\ge1\) bounds one plus the sum of moduli of the converted polynomial coefficients, phase coefficient errors below \(2^{-b-20}/[C(n+1)^3]\) pay for all phase perturbations on that interval, including the constant phase. Request normalized moment errors below \(2^{-b-16}/C\), absorbing the theorem's polynomial accuracy prefactor with extra guard bits. The bit length of such a \(C\) is polynomial by the coefficient bounds. Together with truncation, this gives an interval sum to absolute error at most \(2^{-b-12}M_s\) after restoring the prefactor with the guards below. [Hiary, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2) · [Earlier use with an analytic amplitude and charged coefficient sizes](semiprime-recovery-2026-12-01/consecutive-quotient-readings-by-reciprocal-phase-blocks.md)

## Numerical scales and a direct endpoint alternative

At a single word or line endpoint evaluate the modulus from positive rational logs and the phase from the argument times \(K\). Allow \(O(\log(K+1))\) extra precision bits before multiplication and argument reduction. The positive real part permits an argument in \((-\pi/2,\pi/2)\). In multiplying a normalized chirp sum by the endpoint prefactor, allow further guard bits for its absolute size, bounded before scaling by \(2(n+1)e^{12B}\). Direct evaluation branches sum errors against the positive weight of each site. For adding the intervals and lines, \(\sum_s M_s\) is bounded by the unscaled real-axis sum since every counted endpoint is an actual site on a distinct line. Align line contributions to a common power-of-two scale within a constant factor of the largest \(M_s\), found from endpoint logs, using \(b+2L+O(1)\) fractional bits and discarding negligible terms at that scale. If all surviving marked terms vanish, return zero. Restore \((4N)^E(E)_j\) in scientific notation. The rising factorial may be computed exactly in \(O(1+j\log(E+j+1))\) bits. Together the cuts, missing lines, polynomial approximation and rounding cost less than \(2^{-b}G^{(j)}(t)\) in absolute error.

For \(t>0\) a direct endpoint calculation also works on each retained sign half. Starting from its largest legal \(|d|=D\), write \(|d|=D-2\ell\). Since \(\ell\le D/2\),
\[
 q_t(D-2\ell)-q_t(D)=4t\ell(D-\ell)\ge4t\ell^2.
\]
Using \(\log(a/b')\ge(a-b')/a\) for \(a\ge b'>0\) and \(q_t\le s^2\), each site's modulus is at most \(e^{-4Kt\ell^2/s^2}\) times the real endpoint weight, including the mark. Keeping \(O(1+s\sqrt{(b+L+1)/(Kt)})\) consecutive sites suffices, capped at the available count. At \(E=100NL,\ s=O(\sqrt N)\) and \(t\ge1/2\), direct summation gives polynomial bit work per line. The two-cut construction also covers \(t=0\) and arbitrarily small positive \(t\). The full-strip result uses the real line inventory for \(t<1\). A bound at \(t=1\) would require a separate argument.
