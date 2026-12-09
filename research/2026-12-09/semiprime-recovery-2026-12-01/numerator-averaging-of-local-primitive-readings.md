# Numerator averaging of the local primitive reading

The numerator in the already acquired local reading can be multiplied by a
public integer. Averaging these multiples has an exact divisor projection.
This note computes that projection, its finite averaging error, and the
variance of ordinary independent sampling. It does not acquire the projection
at quarter cost.

Keep the row scale \(H\) and spatial label \(z\) fixed throughout. There is no
row filter, spatial shear, or change of angular center. The inputs are the
completed [primitive reading](primitive-angular-readings-and-the-factor-coefficient.md)
and its [sharp-interval evaluator](sharp-local-intervals-for-primitive-angular-readings.md).
Their evaluation costs must not be replaced by costs depending only on the
bit length of a new numerator.

## Exact row law and the limiting mean

Write
\[
 W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+x^{-1})},\qquad
 A_h=(h/H)W(h/H),\qquad e(t)=e^{2\pi i t}.
\]
For an integer multiplier \(a\ge0\), let \(I_a(z)\) be the expectation of the
primitive reading with numerator \(aN\), under an exponential angle of mean
\(V/H\) starting at zero. Thus the unwrapped numerator \(l\ge0\) in row \(h\)
has probability \((1-q_h)q_h^l\), where
\[
 q_h=e^{-H/(Vh)}.
\]
Grouping all wraps by their residue gives, for \(h>1\),
\[
 I_a(z)=\sum_{h\ge1} A_he(hz)f_h(a),\qquad
 f_h(a)=\sum_{\substack{1\le r<h\\(r,h)=1}}p_{h,r}e(aNr/h),
 \quad
 p_{h,r}=\frac{(1-q_h)q_h^r}{1-q_h^h}.                 \tag{1}
\]
For \(h=1\), set \(f_1(a)=1\). This is the actual exponential angular
distribution, including the primitive gate and all wraps. In particular,
\(\sum_r p_{h,r}\le1\) and \(|f_h(a)|\le1\). All row series below converge
absolutely, since \(A_h\) decays exponentially both near zero and at infinity.

For an integer \(K\ge1\), use the finite uniform multiplier \(0\le a<K\).
The elementary geometric sum
\[
 G_K(t)=K^{-1}\sum_{a=0}^{K-1}e(at)
\]
tends to zero at every nonintegral rational \(t\), and equals one at integral
\(t\). Since \(r\) is a unit modulo \(h\), \(h\mid Nr\) is equivalent to
\(h\mid N\). Dominated convergence therefore gives
\[
 D_{H,V}(z):=\lim_{K\longrightarrow\infty}\mathbb E_{a<K}I_a(z)
   =\sum_{h\mid N}A_hs_he(hz),\qquad
 s_h=\sum_{\substack{1\le r<h\\(r,h)=1}}p_{h,r},\quad s_1=1.
                                                               \tag{2}
\]
This divisor signal is not the original uniform-angular mean \(C_H\).
Equation (2) is a limit identity, not a method for drawing a uniform integer
from an infinite interval.

For balanced semiprimes \(N=pq\), \(p<q<2p\), take \(H=\lceil\sqrt N\rceil\).
When \(1\le V\le H\), both factor coefficients in (2) have an absolute
positive lower bound. To see this for \(p\), retain just the unwrapped values
\(1\le l\le\lfloor p/2\rfloor\), all primitive in this row. Their total mass is
\[
 q_p(1-q_p^{\lfloor p/2\rfloor}).
\]
Here \(q_p\ge e^{-2}\), while
\(\lfloor p/2\rfloor H/(Vp)\ge1/3\). Also \(p/H\) lies in a fixed compact
subinterval of \((0,\infty)\), where \(xW(x)\) has a positive minimum.
The same argument applies to \(q\). The assertion concerns sufficiently large
balanced inputs; the finitely many smaller ones can be handled directly.

## The exact second moment

Put \(d_h=h/(h,N)\). If \(h\nmid N\), then \(d_h>1\) and the row mean is zero.
Two residue terms in \(|f_h(a)|^2\) survive Cesàro averaging exactly when
\(h\mid N(r-r')\), equivalently \(r=r'\pmod {d_h}\). Hence its limiting
second moment is
\[
 v_h=\sum_{u\bmod d_h}
       \left(\sum_{\substack{1\le r<h\\(r,h)=1\\r=u\ (d_h)}}p_{h,r}\right)^2.
                                                               \tag{3}
\]
Rows with \(h\mid N\) are constant in the multiplier and have zero variance.
Parseval in the spatial label removes cross terms between distinct row
indices. Thus
\[
 S:=\lim_{K\longrightarrow\infty}
    \mathbb E_{a<K}\|I_a-D_{H,V}\|_{L^2([0,1])}^2
       =\sum_{h\nmid N}A_h^2v_h.                            \tag{4}
\]
The weights are nonnegative in (3). No cancellation or independence between
different residues is being presumed.

Uniformly on the balanced scale above and \(1\le V\le H\),
\[
                         S\asymp H/V.                      \tag{5}
\]
Here is a proof that keeps the primitive restriction.

If \((h,N)=1\), then \(d_h=h\), so (3) is just the sum of \(p_{h,r}^2\).
Since \(q_h^h=e^{-H/V}\le e^{-1}\), summing the unrestricted geometric series
gives
\[
 v_h\le
 \frac{(1-q_h)^2}{(1-q_h^h)^2}\frac{q_h^2}{1-q_h^2}
 \ll 1-q_h\le\frac{H}{Vh}.
\]
Consequently the coprime rows contribute \(O(H/V)\), by integral comparison
for the smooth exponentially decaying function \(xW(x)^2\).
Every other nondivisor row is a multiple of \(p\) or \(q\), and \(v_h\le1\).
Their total contribution is \(O(1)\), since
\(\sum_{j\ge1} A_{pj}^2+\sum_{j\ge1}A_{qj}^2=O(1)\) when \(p/H,q/H\)
are bounded above and below. This proves the upper bound.

For the lower bound restrict to \(H\le h\le2H\), \((h,N)=1\), and
\(1\le r\le U=\lfloor V\rfloor\), with \((r,h)=1\).
Every admitted weight in (1) is at least \(c/V\): the exponent
\(H/(Vh)\) lies between \(1/(2V)\) and \(1/V\), and \(r\le V\).
The number of these coprime pairs is \(\gg HU\). Indeed, for each \(r\),
Möbius inversion counts
\[
 \#\{H\le h\le2H:(h,r)=1\}
       =H\varphi(r)/r+O(\tau(r)).
\]
Summing uses
\(\sum_{r\le U}\varphi(r)/r=U/\zeta(2)+O(\log(2U))\) and
\(\sum_{r\le U}\tau(r)=O(U\log(2U))\). Equivalently, the positive lower
bound \(\sum_{r\le U}\varphi(r)/r\gg U\) and the displayed error suffice.
The latter bound follows directly from the same Möbius expansion for all
large \(U\), and from positivity for the finitely many smaller \(U\).
Because \(U\le H\), the error \(O(U\log(2U))\) is smaller than \(HU\) for
large \(H\). Deleting the \(O(1)\) rows divisible by \(p\) or \(q\) costs
only \(O(U)\) pairs. Since \(U\ge V/2\), (3) now gives the lower bound
in (5); \(A_h\) is bounded below on these rows.

## Finite banks and ordinary sampling

The limiting mean need not be postulated as an oracle. There are explicit
errors for a finite multiplier bank. At a nonintegral rational of
denominator dividing \(h\),
\[
 |G_K(t)|\le \min(1,h/K).
\]
Together with \(\sum_r p_{h,r}\le1\), this gives
\[
 \|\mathbb E_{a<K}I_a-D_{H,V}\|_2^2
      \ll K^{-2}\sum_h A_h^2h^2
      \ll H^3/K^2.                                      \tag{6}
\]
The divisor rows have exactly zero error. In the second moment of a nondivisor
row, terms with \(h\mid N(r-r')\) agree exactly with their limiting value.
Applying the geometric bound to all the remaining terms gives
\[
 \left|\mathbb E_{a<K}\|I_a-D_{H,V}\|_2^2-S\right|
      \ll K^{-1}\sum_h A_h^2h
      \ll H^2/K.                                        \tag{7}
\]
There is no factor equal to the number of residues in these bounds: the
nonnegative coefficient sums in the first and second moments are at most
one.

In particular, for \(K\ge C HV\), with a sufficiently large absolute \(C\),
the spatially averaged variance about the *finite-bank* mean is at least
\(cH/V\). Subtract (6) from (7) and use (5); the error terms are at most
constant multiples of \(H/(CV)\) and \(H/(C^2V^2)\).
If \(a_1,\ldots,a_M\) are independent uniform members of this finite bank,
then the ordinary sample mean consequently satisfies
\[
 \mathbb E\left\|M^{-1}\sum_{j=1}^M I_{a_j}-D_{H,V}\right\|_2^2
      \ge c\,H/(MV).                                    \tag{8}
\]
The usual identity is variance divided by \(M\), plus the squared bias.
Put \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\).
With \(M,V=\exp(O(Q_N))\), this lower bound diverges on balanced inputs.
Thus this estimator has no bounded mean-square guarantee in the stated
parameter regime, even if its individual readings were supplied without
charge. A second-moment lower bound alone is not a lower bound for every
high-probability success criterion or for a factoring worker. It also gives
no such conclusion about all deterministic quadratures, nonlinear estimators
or control variates.
Equations (6) and (7) are sufficient error bounds; they are not lower bounds
on the bank size required by every possible policy.

## Evaluation cost is a separate issue

Drawing an integer below \(K\) takes only \(O(\log K)\) random bits in
expectation. This does not price the reading with numerator \(aN\).
The completed primitive and sharp-interval arguments use \(N/H^2\le1\).
After the proposed replacement this parameter is \(aN/H^2\); the same proof
has additional numerical dependence on it in the retained Poisson modes
and derivative bounds. In particular their stated theorem does not apply
uniformly to all large multipliers at fixed \(H\) by simply changing
\(\log N\) to \(\log(aN)\).

The multiplier zero is harmless: (1) defines it, and its evaluation is the
zero-reciprocal-phase case of the same transform. The obstacle here concerns
the growing positive multipliers, not a singular definition at zero.

The conclusion is an exact divisor-projection identity with a complete
finite-bank variance calculation. A quarter-cost evaluation of that
projection has not been obtained. No factoring success bound, leading
constant optimization, or general complexity lower bound is claimed.
