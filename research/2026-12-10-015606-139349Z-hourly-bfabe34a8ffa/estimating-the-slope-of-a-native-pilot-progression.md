# Estimating the slope of a native pilot progression

Take odd \(n\ge3\), \(B=\varphi(n)\), an even \(M\asymp n^{3/2}\) with fixed scale bounds, \(P=4M,\ N=M^2\), and a positive mesh denominator \(J\). One session retains \(U\) uniform on the integers in \([JN,2JN)\). Write \(X=U/J,\ q=JPB\) and \(e(x)=\exp(2\pi i x)\). At each scale \(r\) take one actual four-bit native unit-trial record. Use its first two bits to form \(Y_r=+1\) on agreement and \(-1\) otherwise. Records use independent trials conditional on \(U\). [Physical definition](native-unit-trials-and-finite-pilot-factor-recovery.md#uniform-comparison-for-the-native-trial)

Take positive integers \(u,v\), request \(r_j=u+jv\), \(0\le j<h\), and set \(\alpha=uU/q,\ \beta=vU/q\bmod1\). Choosing \(u=v\) gives the first \(h\) multiples. Write \(\|x\|=\operatorname{dist}(x,\mathbb Z)\). There are effective constants \(C,C_0\) such that whenever
\[
 \|\ell\beta\|\ge h^{-1/2}\quad(1\le\ell\le K+1),\qquad
                 K=\lceil C_0\sqrt{\log(2h)}\rceil,                          \tag{1}
\]
the decoder returns \(\widehat\beta\) satisfying
\[
         \min_{\pm}\|\widehat\beta\mp\beta\|\le C h^{-3/2}
\]
with probability at least \(0.9\) conditional on that pilot. The intercept and the damping of the signal are unknown. The decoder uses \(O(h\log(2h))\) arithmetic operations at \(O(\log(2h))\) bits of precision. Including acquisition, the expected bit work is \(h\,\operatorname{poly}(\log(2nJuvh))\). Indeed the coefficient rows \((1,j)\) have \(\det(I+\sum_j(1,j)^\top(1,j))=O(1+h^4)\). The source theorem prices the exact joint word law at this fourth-root determinant cost plus \(h\). [Gram determinant bound for an arithmetic progression](gram-determinant-costs-for-adaptive-native-pilot-scales.md)

## One waveform for all native scales

Uniformly in \(U,r\), the actual conditional mean is
\[
 \mathbb E(Y_r\mid U)=F(rU/q)+O(B/(rP)),\qquad
 F(x)=\sum_{k\ {\rm odd}} A_k e(kx),\qquad
 A_k=\frac{4}{\pi^2 k^2}e^{-\lambda k^2},\quad
 \lambda=\frac{4\pi^2 X}{P^2}\left(1-\frac1{2B}-\frac1{2B^2}\right).       \tag{2}
\]
In particular \(5\pi^2/32\le\lambda\le\pi^2/2\), \(A_{-1}=A_1\ge4e^{-\pi^2/2}/\pi^2\), and \(\sum_{|k|\ge3} A_k<10^{-5} A_1\), with the sum over odd indices. The finite-\(B\) correction in \(\lambda\) is common to all the records.

Put \(R=rP,\ T=\lfloor r^2X\rfloor\). The native anchor estimate couples the first success-time residue to a uniform integer modulo \(R\), independent of the fresh waiting increment, with both deadlines satisfied except on an event of probability
\[
 O\left(n^2/K_r+ R/(B\sqrt{K_r})+H_r n/K_r\right)=O(1/R),
\]
where \(H_r=2r^2N+1,\ K_r=5^{16}(16nrP(4H_r+1))^8\). For a uniform anchor the adjacent sign product has conditional mean equal to the signed Fourier sum of the increment characteristic with weights \(4/[R^2\sin^2(\pi k/R)]\) on signed odd representatives modulo \(R\). This follows by summing the finite geometric progression on the first \(R/2\) sites for the sign taking values \(+1,-1\) on the two halves. The other weights vanish and the weights sum to one. [Anchor crop, block minima and deadline errors](native-unit-trials-and-finite-pilot-factor-recovery.md#uniform-comparison-for-the-native-trial)

At \(\omega=2\pi k/R\), the characteristic of one positive waiting time is \(G=e^{i\omega}/(B-(B-1)e^{i\omega})\). The increment is the sum of \(1+\operatorname{Bin}(T,B^{-2})\) such waiting times, giving characteristic \(G\zeta^T\), where \(\zeta=1+(G-1)/B^2\). For \(|B\omega|\le c\) with a small fixed \(c>0\),
\[
 \log\zeta=i\omega/B-
       \left(1-\frac1{2B}-\frac1{2B^2}\right)\omega^2+O(B|\omega|^3).
\]
Indeed the first two raw moments of a waiting time are \(B,2B^2-B\), and the third is \(O(B^3)\). Taylor expansion of the characteristic followed by that of the logarithm gives this uniform remainder. For every \(|\omega|\le\pi\),
\[
 1-\Re G=\frac{B(2B-1)(1-\cos\omega)}
                     {1+2B(B-1)(1-\cos\omega)},\qquad
 |\zeta|^2\le1-2B^{-2}(1-B^{-2})(1-\Re G).
\]
Since \(T\asymp R^2\), setting \(\epsilon=B/R\) yields \(|\zeta|^T\le\exp[-c_1\min(k^2,\epsilon^{-2})]\).

At low indices \(|B\omega|\le c\), both \(T\log\zeta\) and \(2\pi i k rU/q-\lambda k^2\) have real part at most \(-c_2 k^2\). Their difference is \(O(\epsilon(|k|+|k|^3))\), including the change from \(T\) to \(r^2X\). Integrating the exponential along the segment between these exponents and using \(|G-1|\le B|\omega|\) gives an absolute characteristic error \(O(\epsilon(|k|+|k|^3)e^{-c_2 k^2})\). Replacing the discrete sign weights here by \(4/(\pi^2k^2)\) costs \(O(R^{-2})\) after summation, by expanding the sine denominator. At higher indices the total contributions of both Fourier laws are \(O(e^{-c_3/\epsilon^2})\), using their summable weights. This includes the omitted continuous indices beyond \(R/2\). Summation and the anchor bound prove (2). If \(\epsilon\) exceeds a fixed constant, boundedness already gives its stated error.

## Coarse Fourier location and independent refinement

Take \(h=4m\) first. For \(D_a(t)=a^{-1}\sum_{j=0}^{a-1}e(jt)\) use \(|D_a(t)|\le\min(1,(2a\|t\|)^{-1})\). Compute the normalized Fourier transform of the first \(a=2m\) signs on a power-of-two grid of size between \(64h\) and \(128h\), by zero padding. Choose a grid frequency \(b\) with the greatest computed magnitude.

At a nearest grid point to \(\beta\), the positive fundamental contributes at least \(0.99 A_1\) in magnitude. The conjugate fundamental there is \(O(A_1/\sqrt h)\) by (1) at \(\ell=2\). If a point is at least \(0.8/a\) from both \(\pm\beta\), each fundamental contributes at most \(0.625 A_1\), and at least one contributes \(O(A_1/\sqrt h)\) because the two frequencies are at least \(h^{-1/2}\) apart. The remaining harmonics together contribute less than \(10^{-5}A_1\) anywhere. The physical mean errors in the first block have normalized sum \(O((B/P)\log(2h)/h)\), since \(r_j\ge j+1\). Conditional on \(U\), Hoeffding's inequality for real and imaginary parts and a union bound over the grid give fluctuations below \(0.05 A_1\) everywhere with probability \(1-O(h e^{-c_4 h})\). For sufficiently large \(h\), even with \(O(h^{-2})\) numerical error the chosen \(b\) satisfies \(\|b-s\beta\|<0.8/a\) for one \(s\in\{1,-1\}\).

Hold \(b\) fixed. Demodulate the next and last \(m\)-blocks separately, computing the averages \(Z_1,Z_2\) of \(Y_{r_j}e(-jb)\) at their original indices. Let \(j_1=2m,\ j_2=3m\), and let \(\delta\) be the signed representative of \(s\beta-b\) with \(|m\delta|<0.4\). The main terms are
\[
          z_i=A_1 e(s\alpha+j_i\delta)D_m(\delta),\qquad i=1,2.
\]
They have magnitude at least \(0.75 A_1\), and \(z_2/z_1=e(m\delta)\). For each other odd \(k\) with \(|k|\le K\), (1) at \(|k-s|\) gives \(\|k\beta-b\|\ge h^{-1/2}-0.8/a\ge h^{-1/2}/2\) for large \(h\). Its leakage is \(O(A_k/\sqrt h)\) in each average. Choose \(C_0\) so the total tail at \(|k|>K\) is \(O(h^{-1/2})\). By (2) the physical mean errors here are \(O((B/P)/h)\).

Conditional on \(U\) and the first block, these two new blocks use fresh signs. With probability at least \(0.98\), both averages are within \(C_5/\sqrt h\) of their respective \(z_i\), by Hoeffding at this single selected frequency. Take the principal argument in turns of \(Z_2\overline{Z_1}\), divide by \(m\), and add \(b\) modulo one. The \(0.1\)-turn margin and the fixed magnitude lower bounds give total slope error \(O(h^{-3/2})\). The phases \(s\alpha\) cancel. This leaves one unavoidable choice in this waveform between \((\alpha,\beta)\) and \((-\alpha,-\beta)\). Implement the refinement with a public fallback output if either magnitude is below \(0.3 A_{\min}\), where \(A_{\min}=4e^{-\pi^2/2}/\pi^2\), using approximate magnitudes. The good event always clears the cutoff for large \(h\).

The coarse FFT and the two direct sums need only \(O(\log(2h))\) precision bits with a sufficiently large constant. The FFT has logarithmic depth, polynomial size and bounded twiddle magnitudes; allowing \(O(\log h)\) guard bits controls accumulated errors to \(O(h^{-2})\). The same accuracy suffices in the final argument away from the chosen branch cut on the good event. Otherwise an arbitrary bounded-precision convention at that cut is allowed. For a general \(h\) discard at most three final records and reduce the constants in the separation bound by a fixed factor in the block estimates. A finite initial range of \(h\) is covered by increasing \(C\). This proves the decoding and cost bounds.

## How often the slope condition holds

Write \(D=q/\gcd(v,q)\). On any complete run of \(D\) consecutive pilot integers, \(\beta\) is uniform on the \(D\)-grid. Its \(\ell\)-fold multiple is uniform on the grid of size \(D/\gcd(D,\ell)\). Hence the fraction excluded by (1) is at most
\[
   \frac{2(K+1)}{\sqrt h}+\frac{\sum_{\ell\le K+1}\gcd(D,\ell)}{D}
       =O\left(\sqrt{\frac{\log(2h)}h}+\frac{\log(2h)}D\right).
\]
An incomplete final run changes this unconditional fraction by at most \(D/(JN)\le PB/N=O(n^{-1/2})\). The conditional guarantee in (1) applies to every good pilot, including in an incomplete run.

One arithmetic subcase uses the multiples of \(v=JPv_0\) with written \(v_0\ge1\). Now \(D=B/\gcd(B,v_0)\). If \(D\le c h^{3/4}\) for a sufficiently small constant \(c\), verified factorization is possible in \(O(\log(2h))\) expected fresh sessions under this promise. For \(D>(\log(2h))^4\), the excluded full-run fraction above is less than half the unit fraction \(\varphi(D)/D\) for large \(h\). Indeed \(\varphi(D)/D\ge1/(1+\log_2 D)\) by ordering its prime divisors. Complete runs cover at least half the pilot interval for all sufficiently large \(n\). Thus with probability \(\Omega(1/\log(2h))\) the signed slope has reduced denominator \(D\), obeys (1), and is measured within \(1/(3D^2)\). Compute the convergents of the dyadic answer and test their denominators. The small error includes the numerical rounding, and either sign gives the same denominator.

At every trial also test all integers \(d\le\lceil(\log(2h))^4\rceil\) to cover the smaller \(D\) case. For each candidate \(d\), try the odd-modulus factorization procedure with exponent \(v_0d\), with a polynomial step cap. A trial accepts only a prime factorization verified by multiplication and primality. At \(d=D\) the exponent is a multiple of \(\varphi(n)\). At any unresolved multi-prime node a fresh uniform unit then yields a proper gcd from its power-of-two ladder with probability at least \(1/2\); prune primes and perfect powers directly. There are \(O(\log n)\) successful splits, so \(O(\log(2+\log n))\) attempts per node give a uniform positive probability of verified completion. Failed candidate tests and retries have polynomial bit cost in the written sizes. Finite initial input ranges can be handled directly. [Factoring from a matched exponent](certifying-short-relations-between-two-native-pilot-scales.md#turning-a-match-into-complete-factors)

The same small-conductor promise also permits a direct two-list search for a multiple of the order of the known \(v_0\)-th powers, using \(O(\sqrt{D_{\max}})\) list entries for a supplied upper bound \(D_{\max}\ge D\). Apply the same certificate construction to baby and giant exponents in the interval \(1,\ldots,O(D_{\max})\). This arithmetic comparison distinguishes the slope precision obtained from the observed words from the work of a factor search. For \(D\asymp n\), a progression of subpower length has spacing resolution \(h^{-3/2}\) much coarser than \(1/D\).
