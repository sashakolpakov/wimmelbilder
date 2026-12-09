# Stationary projector traces and complementary-divisor estimates

Let \(m>1\) be odd, \(M=m^2\), and \(e_M(x)=\exp(2\pi i x/M)\). Define
\[
 F_m(a)=\sum_{z^2=1\ (M)}e_M(az),\qquad
 D=\prod_{p\mid m}(1+1/p),\qquad B=m^2D,\qquad q=2^{\omega(m)}.
\]
Take \(r,s\bmod M\) with \(rs=-1\) and \(a=r-s\) a unit. Let \(P\) be a uniform projector onto a rank-one summand of \((\mathbb Z/M)^2\), with rank one at every local component. Put \(g=sI+aP\) and \(J=\operatorname{diag}(1,-1)\). Then
\[
                   \mathbb E\, e_M(\operatorname{tr}(Jg))=F_m(a)/B .          \tag{1}
\]
The supplied split-eigenvalue law of the quaternion companion construction draws \(g\) exactly without factoring. At \(r=1,s=-1\), the numerator is the fixed signed reading \(F_m(2)=m^{-1}\mathrm{Kl}_{m^2}(1,1)\). This gives a mean representation of that reading. Its calibration and sampling variance matter for the associated comparison. [Companion law, Section 4](metacommutation-and-the-real-companion-class-diagonal.md) and [fixed-entry comparison](fixed-kloosterman-entry-and-one-signed-cubic-comparison.md)

## Stationary projectors and one affine chart

For \(d=m,M\), the projective line over \(\mathbb Z/d\) has \(dD\) points. Indeed primitive columns number \(d^2\prod_{p\mid d}(1-p^{-2})\), and each line has \(\varphi(d)\) generators. For a fixed generator \(u\), its \(d\) dual rows \(v\) with \(vu=1\) give precisely the projectors \(uv\) with this image. Thus there are \(d^2 D\) projectors. Uniform primitive columns followed by uniform dual rows give the uniform projector since every projector has the same number of presentations. A gcd test for column primitivity accepts with probability at least \(1/\zeta(2)\).

Write \(P_0=P\bmod m\). Every such projector lifts, by lifting a basis for its two complementary lines. Conjugating a fixed lift \(P_*\) by \(I+mX\) gives \(P_*+m[X,P_0]\bmod M\). The centralizer of \(P_0\) has \(m^2\) elements since it is diagonal in a basis adapted to its image and kernel. Consequently each orbit has \(m^2\) elements, accounting for all lifts by the two projector counts above. Averaging over \(X\bmod m\) annihilates the phase unless \([P_0,J]=0\bmod m\), by the nondegenerate matrix trace pairing and the unit \(a\). Since two is invertible this means \(P_0\) is diagonal. Then \(P_{12}P_{21}=0\bmod M\), so \(P_{11}^2=P_{11}\bmod M\). It is the unique idempotent lifting \((P_0)_{11}\), because \(2(P_0)_{11}-1\) is a unit. As \(P_0\) runs over its \(q\) diagonal choices, \(z=2P_{11}-1\) runs over the square roots of one modulo \(M\). Now \(\operatorname{tr}(Jg)=a(2P_{11}-1)\), proving (1).

When the first coordinate of an image generator is a unit, normalize it to \(u=(1,t)^{\mathsf T}\) and use \(v=(1-tw,w)\). In this chart \(t,w\) are independent uniform residues modulo \(M\). Its conditional mean is \(e_M(a)/M\), because the phase is \(e_M(a)e_M(-2atw)\) and summation over \(w\) keeps precisely \(t=0\). The probability of this chart is \(1/D\). The second chart, where the second coordinate of the generator is a unit, contributes \(e_M(-a)/B\) to the unconditional mean. Their overlap has mean zero since \(t\) is a unit there. Thus the two known roots contribute \(C=e_M(a)+e_M(-a)\) to \(F_m(a)\).

## Variances under conditioning

Use complex variance \(\mathbb E|X-\mathbb EX|^2\). For the moment regard \(B\) as supplied. The direct estimate \(B e_M(\operatorname{tr}(Jg))\) has variance \(B^2-|F_m(a)|^2\). Its real part has variance \(B^2/2+BF_m(2a)/2-F_m(a)^2\), by (1) at \(2a\). After replacing the phase by its conditional expectation given \(P_0\), the rescaled variance is \(Bq-|F_m(a)|^2\), since precisely \(q\) of the \(B\) reduced projectors survive.

One can integrate more by conditioning on the image line. For a primitive column \(u=(u_1,u_2)^{\mathsf T}\) modulo \(M\), its dual rows are \(v_0+t(-u_2,u_1)\). Summation in \(t\) vanishes unless \(u_1u_2=0\bmod M\). At each prime-power component primitivity makes one coordinate a unit, so the other must be zero. Call such a line a coordinate line at every prime. Its conditional phase is \(e_M(az)\), where \(z=1\) on the components with first coordinate a unit and \(-1\) on the others. Every other line gives zero. There are \(q\) such lines in the full projective line of size \(B\).

Now retain just the image line \(L_0\bmod m\). Each has \(m\) equiprobable lifts to modulus \(M\), by the line counts or a local affine chart. A coordinate line at every prime modulo \(m\) has exactly one lift of that type modulo \(M\). Therefore the conditional phase given \(L_0\) is \(m^{-1}e_M(az)\) on those \(q\) lines and zero on the rest. After scaling by \(B\), the variance becomes
\[
                       m D q-|F_m(a)|^2.                                      \tag{2}
\]

## A single coordinate and its complement

Draw a uniform primitive column \((x,y)^{\mathsf T}\bmod m\). Let \(d=(x,m)\) and \(e=m/d\). Write \(d\parallel m\) when \((d,e)=1\). For every such divisor,
\[
 \Pr[(x,m)=d]=1/(dD),\qquad
 z_d=-1\bmod d^2,\quad z_d=1\bmod e^2 .                                     \tag{3}
\]
For the probability, there are \(\varphi(e)\) choices of \(x\) with this gcd and \(m\varphi(d)/d\) choices of \(y\) making the column primitive. Divide by the primitive-column count and use \(\varphi(d)\varphi(e)=\varphi(m)\). The CRT description gives \(z_d\) from the gcd alone, also at the endpoints with a modulus-one condition omitted. If \(d\) is not unitary, some prime-power component of \(x\) is neither a unit nor zero, precluding a coordinate line. If \(d\parallel m\), primitivity forces \(y\) to be a unit at the primes of \(d\), and \(y\bmod e\) is uniform. The image line has the required form exactly when \(y=0\bmod e\), of conditional probability \(1/e\). Thus the expectation of the original phase given \(x\) is \(e_M(az_d)/(me)\) on the unitary branch and zero otherwise.

Without knowing \(D\), let \(U=d e_M(az_d)\) on \(d\parallel m\) and zero otherwise. It has the exact raw moments
\[
            \mathbb E U=F_m(a)/D,\qquad
            \mathbb E|U|^2=D^{-1}\sum_{d\parallel m}d .                       \tag{4}
\]
The raw variance is the second moment minus \(|F_m(a)/D|^2\).

Subtract the two public roots and pair \(d\) with \(e\), for which \(z_e=-z_d\). On a proper unitary divisor \(1<d<m\), output
\[
                  V=\frac{m}{d+e}\,L_d,\qquad
                  L_d=e_M(az_d)+e_M(-az_d).
\]
Output zero on every other branch. Summing (3) over both orientations of each pair gives
\[
 \mathbb EV=(F_m(a)-C)/D,\qquad
 \mathbb E V^2=
 \frac1D\sum_{\substack{1<d<\sqrt m\\d\parallel m}}
               \frac{m}{d+m/d}\,L_d^2 .                                       \tag{5}
\]
The variance is \(\mathbb E V^2-(F_m(a)-C)^2/D^2\). In particular \(\mathbb E V^2\le(4/D)\sum_{1<d<\sqrt m,\,d\parallel m}d\). Implementing one draw uses gcd, CRT and a root of unity, all in polynomial bit time for a compact exact output. The sums over divisors in (4) and (5) describe moments and are not required by the sampler.

For calibration, draw fresh independent primitive columns until the first coordinate is a unit. The draw count \(G\) is geometric with mean \(D\) by (3) at \(d=1\), and \(\mathbb E G^2=2D^2-D\). Also \(D=\prod_{p\mid m}(1+1/p)\le\sum_{j=1}^m1/j\), so the procedure has polynomial expected bit cost. Then \(C+GV\) has mean \(F_m(a)\) and variance \((2D^2-D)\mathbb E V^2-(F_m(a)-C)^2\). One can also compare the mean of \(V+(C-1)\mathbf1_{d=1}\) to zero. Its mean is \((F_m(a)-1)/D\), so an additive margin for \(F_m(a)\) must be divided by \(D\).

For distinct primes \(m=pq'\), the proper event has probability \((p+q')/(mD)\). On this event the calibrated estimate with supplied \(D\) gives the same residual \(D m L_p/(p+q')\) from either orientation. Its second moment is exactly \(Dm L_p^2/(p+q')\), at most \(4D\min(p,q')\). It attains the Cauchy–Schwarz lower bound \(|F_m(a)-C|^2/\Pr(\text{proper event})\) for unbiased residual estimates that vanish outside this event under this particular proposal. This explains the remaining variance when the mixed phase is appreciable. No such lower bound has been imposed on estimators with a different source of information.

## Products sharing an image line

Choose one uniform image line modulo \(M\) and conditionally independent uniform projectors \(P_i\) onto that line. For any unit frequencies \(a_1,\ldots,a_k\) with \(k\ge1\), conditioning on the line gives
\[
  \mathbb E\prod_{i=1}^k e_M(a_i\operatorname{tr}(JP_i))
                =\frac{F_m(\sum_i a_i)}{B}.
\]
Every factor vanishes in conditional expectation off the same \(q\) lines. On a retained line their phases multiply. The identity also allows a nonunit total frequency. In particular using opposite frequencies gives the positive probability \(q/B\). If only the line modulo \(m\) is shared and the projectors are otherwise conditionally independent, the same argument gives \(m^{1-k}F_m(\sum_i a_i)/B\). Applying (2) to the product after multiplying by \(Bm^{k-1}\) gives variance \(mDq-|F_m(\sum_i a_i)|^2\) for the conditional estimate. Hence these exact cross-projector operations change which frequency is read, while the same coordinate-line event controls their conditioned normalization.
