# Two quasiconvex rational functions detect the integer product boundary

On the ordinary positive operand rectangle, two explicit bounded rational functions with convex sublevel sets give a signed measurement concentrated on the proper divisors of any composite \(N\). Their numerical degrees and coefficient bit lengths are polynomial in \(L=\operatorname{bitlen}N\). Each denominator is strictly positive throughout the rectangle. This identifies an all-input family for which acquiring two fine scalar sums would suffice for factorization.

Take \(N\ge4\), \(1\le x,y\le N\), \(A=2^{2L}\), \(\epsilon=2^{-4L}\), and \(B=40(L+1)\). Define
\[
               t_-=N-\tfrac12-xy,\qquad t_+=N+\tfrac12-xy.
\]
Both arguments are in \([-A,A]\). We first construct an odd, strictly increasing rational function \(R\) on this interval, close to \(S(t)=(\pi/2)t/\sqrt{t^2+\epsilon^2}\). Only rational numbers enter the description of \(R\).

## A rational approximation that preserves monotonicity

For real \(t\), elementary integration gives
\[
                 S(t)=t\int_0^\infty\frac{du}{t^2+\epsilon^2+u^2}.
\]
Use dyadic panels \([a,2a]\) covering \([2^{-B}\epsilon,2^{B+1}A]\). With \(c_a=5a^2/2\) and \(m=2B\), put
\[
  R(t)=t\sum_a\sum_{j=0}^{m-1}
      \frac{\displaystyle\int_a^{2a}(c_a-u^2)^j\,du}
           {(t^2+\epsilon^2+c_a)^{j+1}}.                          \tag{1}
\]
Each integral is the integral of a polynomial over a rational interval and can be computed exactly by the binomial formula. The number of panels is \(2B+1+6L\), and (1) has \(O(L^2)\) terms. A common denominator is \(\prod_a(t^2+\epsilon^2+c_a)^m\). It has degree \(O(L^2)\). The dyadic panel endpoints have \(O(L)\) bits in their ordinary numerator and denominator. Powers through order \(O(L)\), the binomial coefficients, and the integers \(2s+1\) from the integrated monomials give polynomial coefficient bit lengths, also after taking the displayed common denominator. In a fixed number of variables, expanding (1) and substituting either \(t_\pm\) thus costs polynomial bit work. The resulting denominator is positive for real operands.

For complex \(z=v+iw\) with \(|v|\le A+1\) and \(|w|\le\epsilon/4\), put \(W=z^2+\epsilon^2\) and \(D=v^2+15\epsilon^2/16\). Then \(\Re W\ge D\) and \(|z|\le\sqrt D\). The integral defining \(S\) extends holomorphically across all the disks of radius \(\epsilon/4\) centered on \([-A,A]\), with
\[
               \int_0^\infty \frac{|z|\,du}{|W+u^2|}\le\pi/2.
\]
The omitted lower tail has modulus at most \(2^{1-B}\), using \(|z|/D\le2/\epsilon\); the upper tail has modulus at most \(2^{-B}\), using \(|z|\le2A\) on the disks. On each panel \(|c_a-u^2|/|W+c_a|\le3/5\). The finite geometric identity gives (1) with a pointwise remainder bounded by \((3/5)^m |z|/|W+u^2|\) inside the integral. Thus on every such disk
\[
                 |R-S|\le 5\,2^{-B}.
\]
Cauchy's derivative estimate gives \(|R'(t)-S'(t)|\le20\,2^{-B}/\epsilon\). Meanwhile,
\[
 S'(t)=\frac{\pi\epsilon^2}{2(t^2+\epsilon^2)^{3/2}}
             \ge\frac{\epsilon^2}{3A^3},\qquad |t|\le A.
\]
The choice of \(B\) makes the derivative error smaller than half this lower bound. This proves strict monotonicity on the entire real interval, including the tails.

## Two admissible energies and their signal

Use \(Q_\pm(x,y)=2+R(t_\pm)\). Both lie between 0 and 4. Since \(R\) is strictly increasing, every sublevel on the positive rectangle is empty, full, or the intersection with a set \(xy\ge c\). For \(c>0\) this is the epigraph \(y\ge c/x\), a convex set. The same argument gives convex sublevels for every positive weighted average of these two energies, because each decreases as a function of the product. Shape is a statement on the real rectangle.

At integer words, \(|t_\pm|\ge1/2\). The elementary inequality \(1-(1+u)^{-1/2}\le u/2\) gives
\[
 |Q_\pm-(2+(\pi/2)\operatorname{sign} t_\pm)|\le4\epsilon^2.
\]
Write \(f=e^{-Q_-}-e^{-Q_+}\). It is nonnegative throughout the real rectangle. Every word of product \(N\) has the same value
\[
 v_N=e^{-2-R(-1/2)}-e^{-2-R(1/2)}>1/3.
\]
Indeed its limiting plateau gap is \(e^{-2+\pi/2}-e^{-2-\pi/2}>1/2\), and \(e^{-s}\) is 1-Lipschitz for \(s\ge0\). For every other integer product the two signs agree, so \(0\le f\le8\epsilon^2\). On \([2,N-1]^2\) any composite has a proper pair, and the total squared mass away from proper pairs is at most \(64N^2\epsilon^4\). The proper-pair fraction exceeds \(1/2\), uniformly in \(N\). Neither energy has large variation on the box. The cancellation compares two nearby product thresholds.

Two output contracts follow.

- On any supplied proper prefix rectangle, \(\sum f\) is below \(8N^2\epsilon^2<1/32\) when the rectangle has no proper pair and is above \(1/3\) when one is present. Absolute errors at most \(1/32\) on each of the two positive sums \(\sum e^{-Q_-}\), \(\sum e^{-Q_+}\) permit a fixed threshold between the cases. Bisection on the upper \(x\) endpoint followed by exact division recovers a proper divisor. Since each positive sum is at most \(N^2\), \(O(L)\) relative precision bits suffice at each query. Counting every bisection uses \(O(L)\) pairs of queries.
- On the full rectangle the two weighted global sums with ordinary mark \(x\) give \(S_x=\sum x f\). The exact product words contribute \(v_N\sigma_1(N)\), where \(\sigma_1(N)=\sum_{d\mid N}d\). The other words contribute at most \(8N^3\epsilon^2\). Fine absolute errors at most \(1/128\) on each global sum suffice to round \(S_x/v_N\) to \(\sigma_1(N)\). Evaluating \(v_N\) to absolute error \(2^{-4L-10}\) costs polynomial bit work by (1) and the exponential on a bounded real interval; using \(v_N>1/3\) and \(\sigma_1(N)\le N^2\) leaves total error below \(1/2\). The classical Bach–Miller–Shallit reduction gives randomized polynomial-time complete factorization from this single divisor sum. [Divisor-sum recovery and primary source](semiprime-recovery-2026-12-01/one-global-weighted-binary-power-sum-and-factorization.md#recovery-and-its-invoice)

The same prefix and weighted-sum arguments can use the rational difference \(Q_+-Q_-\) directly. On exact words this has the common value \(2R(1/2)>2\), and elsewhere it is at most \(8\epsilon^2\). Formula (1) now reduces the missing sums to a written polynomial-size list of terms with denominator \(((N\pm1/2-xy)^2+\epsilon^2+c_a)^{j+1}\); signed coefficient scales and the requested error still have to be paid by any joint summation procedure.

The [polynomial-energy factor windows](factor-windows-from-rational-quasiconvex-exponential-banks.md) and [Gram blocks](fine-gram-blocks-for-rational-quasiconvex-exponential-banks.md) use **polynomials with rational coefficients**. Here the phase itself is a quotient. Its denominator introduces complex poles close to a physical product threshold. A Taylor expansion in that phase gives rational functions of the operands, so the ordinary polynomial estimates used to acquire those windows and blocks do not apply. Formula (1) supplies the phases and their all-input visibility. Fine joint summation on the full rectangle is the open operation.
