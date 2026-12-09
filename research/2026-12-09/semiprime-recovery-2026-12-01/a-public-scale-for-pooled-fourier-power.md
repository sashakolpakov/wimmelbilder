# A public scale for pooled Fourier power

Averaging the two complementary mask powers removes the need to choose a favorable channel. A narrower aperture promise also removes the division by an unknown bin power: one publicly scaled numerator already approximates the desired cosine uniformly. This is a statement about a population statistic. An efficient procedure for obtaining that statistic from the available signed records is not supplied here.

## Absolute spectral weights

Keep a fixed good naming table selecting the primitive quadratic character of an odd squarefree conductor `s>1` dividing the odd input `N`. This includes repeated prime factors in `N`. Let `t` be a power of two, `M=tN`, `P=ts`, and `Q=N/s`, so `M=PQ`. Use the signals and complementary masks in [the general-input reduction](one-balanced-fourier-reading-for-general-inputs.md). Fourier transforms here use the factor `1/M`; their squared magnitudes are absolute powers, not powers divided by the signal norm.

For `t=1`, the power at frequency `Qj` is `1/P` when `gcd(j,s)=1`, and zero otherwise. For `t>=2`, average the powers of the two mask channels. The average power at `Qj` is

\[
 \rho(j)=\frac2P\,\mathbf1_{j\ \operatorname{odd},\ (j,s)=1}.
\]

Indeed write each mask as a length-`t/2` complementary sequence followed by its negative. Its transform vanishes at even mask frequencies. At an odd frequency its unnormalized transform is twice that of the half sequence. Complementarity says the sum of the squared half-sequence transforms is `t` at every point of the unit circle. Dividing by `t²` and averaging therefore gives `2/t` at odd frequencies. The character contributes `1/s` on its primitive frequencies. CRT identifies the support with the units modulo `P`; this uses `gcd(t,s)=1` and does not require `gcd(s,Q)=1`. Both channels have norm squared `phi(s)/s`, consistently with summing these absolute weights. [Mask construction](balanced-period-fourier-reduction.md#a-single-binary-mask-preserves-the-resolving-sign)

Put `kappa=1` for `t=1` and `kappa=2` otherwise. Let `J` be the corresponding support, a subset of the full `P`-grid containing `1`. In both cases the absolute pooled weights are `kappa/P` on `J`.

## Scaling the numerator

For an integer `2<=W<P`, set

\[
 f_j=\left|\frac1W\sum_{a=0}^{W-1}
       e\bigl(a(j/P-1/W)\bigr)\right|^2,
 \qquad \alpha=W/P,
 \qquad e(x)=\exp(2\pi i x).
\]

Full-grid orthogonality gives `sum_j f_j=P/W`: in the expanded square, `|a-b|<P`, so only `a=b` survives. At any integer lag `c`, define the pooled numerator and its public rescaling by

\[
 B(c)=\sum_{j\in J}\frac{\kappa}{P}f_j
              \cos(2\pi cj/P),\qquad
 R(c)=\frac W\kappa B(c)
     =\alpha\sum_{j\in J}f_j\cos(2\pi cj/P).
\]

The nonnegative coefficients in the last sum have total at most one. Hence `|R(c)|<=1` for every lag. The scale `W/kappa` is public. No value of `P`, `s`, `phi(s)`, or the total bin power is used to specify this scale. The statistic is linear in Fourier power, and remains quadratic in the underlying signal.

The coefficient of the fundamental harmonic is `a_1=alpha f_1`. For `delta=1-alpha`, the sine quotient and `|sin x|<=|x|` imply

\[
 f_1\ge\left(\frac{\sin(\pi\delta)}{\pi\delta}\right)^2
       \ge 1-\frac{\pi^2\delta^2}{3}
\]

in the range below. The last inequality follows by squaring `sin x/x>=1-x²/6`; the relevant right side is positive. Thus, if

\[
                 0.999\le W/P\le0.9995,
\]

then `a_1>0.9989967`. The mass at every other harmonic is at most `1-a_1`, including any deficit from deleting nonprimitive harmonics. Consequently

\[
 \left|R(c)-\cos(2\pi c/P)\right|
 \le 2(1-a_1)<0.00201.                                  \tag{1}
\]

This bound needs no small-prime density estimate and no selection of one favorable channel. If `c=round(Mv/B)` at a public grid, rounding changes the fundamental cosine by at most `pi/P`. For `P>=10000`, (1) therefore gives pointwise error below `0.002325` from `cos(2pi Qv/B)`.

The narrower width promise does not require a larger asymptotic width search. A geometric list of real widths with ratio `1+1/10000`, rounded down to integers, has a member in this interval for every `P>=10000`. To check this, choose the largest list value whose rounded width is at most `0.9995P`. Its successor exceeds that upper endpoint, so the selected width is greater than `0.9995P/(1+1/10000)-1`, which is above `0.999P` for `P>=10000`. The list through `M` has `O(log M)` entries with an absolute constant. Trial division through the fixed constant 10000 handles any selected conductor below that size, regardless of the full input size.

A bounded response whose conditional mean approximates `R(c)` to grid-averaged absolute error `0.005` would therefore satisfy the cosine separation needed by the existing reconstruction, with room in its `0.01` error allowance. This is a sufficient interface with public normalization. The scale multiplies an absolute power of order `1/W`; the proof does not turn additive constant-accuracy power estimates into the required reading.

## Exact unpadded singleton identity

For `t=1`, `s=p` a prime proper divisor of `N`, and `W<p`, the denominator is even exactly public. Here `p<=N/3`, so the centered kernel support below does not overlap itself modulo `N`. Write

\[
 K(h)=\sum_{k\bmod N}f(k/N)e(kh/N),\qquad
 T(h)=\tfrac12\{K(h+c)+K(h-c)\},
\]

where `f(x)=|W^{-1}sum_{a<W}e(a(x-1/W))|²`. On the centered support,

\[
 K(h)=\frac NW(1-|h|/W)_+e(h/W),
 \qquad K(0)=N/W.
\]

The two possible signs in the Fourier convention give conjugate kernels and the same real powers. Since `f(0)=0`, both `sum_h K(h)` and `sum_h T(h)` vanish. The character autocorrelation is

\[
 C_p(h)=\frac1N\sum_x\chi_p(x)\chi_p(x+h)
       =\mathbf1_{p\mid h}-\frac1p.
\]

Therefore the denominator is `N^{-1}sum_h C_p(h)K(h)=1/W`, since only `h=0` is a multiple of `p` in the support of `K`. The normalized numerator is exactly

\[
                 R(c)=\frac WN\sum_{p\mid h}T(h).          \tag{2}
\]

At `W` comparable to `p`, each support window around `c` or `-c` has only a bounded number of these hidden multiples. Equation (2) removes an unknown normalization; it does not locate the multiples. A proper nonzero nonunit lag would already reveal a divisor by gcd. The [prescribed-lag source](prescribed-lag-samples-for-a-fixed-quadratic-conductor.md) supplies a signed product at a chosen lag but has not been shown to evaluate (2) at the target cost.

## Relation to one individual conditional reading

The public-scale statistic also approximates the conditional mean on one fixed favorable individual channel, not just the fundamental cosine. This comparison was supplied by the companion and checked directly here. Let `w_j` be the scaled pooled weights above, `a=w_1`, and `d=1-a`. Choose an individual channel whose scaled weight at one is at least `a`, and multiply all its weights by a common factor so that its weight at one becomes exactly `a`. Write the resulting weights as `v_j`. Positivity and pooling imply `0<=v_j<=2w_j` for every other harmonic. Therefore

\[
 \sum_j|v_j-w_j|\le\sum_{j\ne1}w_j\le d,
 \qquad 1-d\le\sum_jv_j\le1+d.
\]

Renormalizing the `v_j` to total one changes their total absolute mass by at most `d`. That normalization is exactly the individual channel's bin-conditioned distribution, because the common rescaling cancels. For every lag, the difference between its cosine mean and `R(c)` is consequently at most `2d<0.00201`. The same selected channel works for all lags and grids. For `t=1` use the sole channel. Thus mean error `0.005` against `R` also gives error below `0.00701` against an actual favorable conditional mean on the narrower width schedule. No selection or sampling of that channel is used to define the pooled statistic.

## Scope

The new result is the public scaling and uniform population approximation (1), together with the exact singleton identity (2). Pooling means averaging channel powers, not averaging channel signals before squaring and not averaging separately normalized conditional readings. The original fixed-table law, masks, and general-input setup remain the inputs. Acquisition of the scaled numerator at classical expected `L_N[1/4,O(1)]` cost remains open.
