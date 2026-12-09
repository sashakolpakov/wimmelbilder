# Trace bins on elongated displacement lines

On sufficiently elongated scales, every cell of the two-coordinate residue table has the same mass up to a joint absolute error. The displacement residue is then determined by the two coordinates. In particular, the mass in one trace bin with zero displacement **modulo a prime** is given by a quadratic character and a common computable integral.

Take odd \(N\ge3\), \(H=2^i\lceil\sqrt N\rceil\) through the first such height at least \(N\), \(J=N/H\), and \(k\) the least power of two at least \(\max(2,J)\). Thus \(1/2<J\le H\) and \(J\le k\le4J\). Give each integer pair \(hj\equiv N\bmod k\) displacement and weight
\[
 t=(N-hj)/k,\qquad
 W(h,j)=\exp[-\pi\{((h+t)^2+D^2t^2)/H^2+j^2/J^2\}],
 \qquad D\in\mathbb Z_{\ge1}.
\]
These are the weights of the labeled displacement reading. The earlier spatial controls compare weighted central-arc norms on a balanced scale. Here we estimate the complete residue table on a fixed elongated scale in total absolute error. [Labeled displacement lines](labeled-displacement-lines-across-factor-ratios.md) · [Spatial controls on rational bands](optimal-controls-on-rational-product-frequency-bands.md)

Let \(m\ge3\) be odd, \(b\ge1\), and \(P=b+\lceil\log_2(2NDm)\rceil+5\). There is an absolute constant \(C\) such that the conditions
\[
                 H/J\ge C(D+1)mP,\qquad J\ge C(D+1)mP                 \tag{1}
\]
suffice. Define
\[
 A(x)=(k-x)^2+D^2x^2,\quad
 G(x)=\frac{H}{\sqrt{A(x)}}\exp[-\pi(x^2/J^2+D^2J^2/A(x))],
 \qquad U_0=\tfrac12\int_{\mathbb R}G(x)\,dx .
\]
Write \(C_{ar}\) for the sum of \(W\) on the cell \(h\equiv a,\ j\equiv r\bmod m\), retaining the original modulus \(k\). Then
\[
             \sum_{a,r\bmod m}|C_{ar}-U_0/m^2|\le 2^{-b-2}.         \tag{2}
\]
In particular a complex table \(F(h,j,t\bmod m)\) of modulus at most one gives
\[
 \left|\sum_{hj\equiv N\bmod k} WF(h,j,t)
 -\frac{U_0}{m^2}\sum_{a,r\bmod m} F(a,r,k^{-1}(N-ar))\right|
 \le 2^{-b-2}.                                                       \tag{3}
\]
The inverse and the arguments of \(F\) in the finite sum are modulo \(m\). The same estimate holds for a table chosen using \(N\).

## A common mass for all cells

Only odd \(j\) occur. For fixed odd \(j\) and arbitrary \(a\), the conditions on \(h\) are \(h\equiv N/j\bmod k,\ h\equiv a\bmod m\). They select one progression of step \(km\). The real Gaussian in \(h\) satisfies
\[
 ((h+t)^2+D^2t^2)/H^2
 =\frac{A(j)}{k^2H^2}(h-h_*)^2+\frac{D^2J^2}{A(j)}
\]
for a real center \(h_*\), by completing the square. The fixed-\(j\) Poisson sum on the progression has zero Fourier mode \(G(j)/m\). Its other modes, relative to that positive term, have moduli \(\exp[-\pi H^2\nu^2/(m^2 A(j))]\), \(\nu\in\mathbb Z\setminus\{0\}\). This also follows from the unary row formula with the progression step enlarged by \(m\). [Unary row calculation](random-reference-phases-on-elongated-displacement-lines.md)

Choose \(R=\lceil C_1\sqrt P\rceil\). For \(|j|\le JR\), one has \(\sqrt{A(j)}\le k+(D+1)JR\); the first inequality in (1) guarantees \(H/(m\sqrt{A(j)})\ge R\) on increasing \(C\). Thus the sum of the relative errors is \(O(e^{-cR^2})\). After summing over all \(a,j\), the absolute error costs \(O(H e^{-cR^2})\), since \(A(x)\ge k^2D^2/(1+D^2)\ge k^2/2\) on the real line and \(\sum_jG(j)=O(H)\). For \(|j|>JR\), both the sum of the zero modes and the sum of the original positive weights over all cells cost \(O(H e^{-c'R^2})\). For the latter, sum the Gaussian over the original \(h\)-progression of step \(k\); each row has mass \(O((1+H/k)e^{-\pi j^2/J^2})\). Consequently, in total absolute error we may replace each \(C_{ar}\) by \(m^{-1}\sum_{j\ {\rm odd},\ j\equiv r\bmod m}G(j)\).

The remaining \(j\)'s in a cell constitute one class modulo \(2m\). To apply Poisson summation again, extend \(G\) to \(|\Im x|\le c_2k/(D+1)\). Indeed
\[
 \Re A(x+iy)=A(x)-(1+D^2)y^2\ge k^2/3
\]
for real \(x\) and this range of \(y\), choosing \(c_2\) small. The positive-real-part square root is analytic there, and \(\Re(1/A)>0\). Since \(k\le4J\), the strip bound is \(|G(x+iy)|\le C_2(H/k)e^{-\pi x^2/J^2}\). Shifting the Fourier contour gives
\[
 |\widehat G(\xi)|\le C_3(HJ/k)\exp[-c_3 k|\xi|/(D+1)]
\]
with the \(e^{-2\pi i x\xi}\) convention. Each cell now has zero mode \(\widehat G(0)/(2m^2)=U_0/m^2\). Summing the moduli of every other mode over all \(m^2\) cells costs at most \(C_4H\sum_{\nu\ge1}\exp[-c_4 k\nu/(m(D+1))]\). The second condition in (1) bounds this by \(2^{-b-3}\). Taking \(C_1\) large in the first truncation and then \(C\) large proves (2).

## Trace contrasts and their cost

For an odd prime \(m=\ell\nmid N\), take \(F=\mathbf1_{t=0\bmod\ell}\mathbf1_{h+j=g\bmod\ell}\). In (3) the permitted ordered pairs satisfy \(ar=N,\ a+r=g\bmod\ell\). There are exactly \(1+(\frac{g^2-4N}{\ell})\) such pairs, including one when the discriminant is zero. The single-bin mass is consequently
\[
       \frac{U_0}{\ell^2}
          \left(1+\left(\frac{g^2-4N}{\ell}\right)\right)
          + O(2^{-b-2}),                                           \tag{4}
\]
with the absolute error in (3). A difference of two bins satisfies that same error bound by taking their signed difference as \(F\). For a Fourier contrast \(F=e_m(uh+vj+wt)\), \(e_m(x)=\exp(2\pi i x/m)\), put \(K=k^{-1}\bmod m,\ d=\gcd(w,m)\). The normalized residue average in (3) is zero unless \(d\mid u,v\). Otherwise it equals \((d/m)e_m(wKN+v r_0)\) for any solution of \(wK r_0=u\bmod m\), by summing first over \(a\). This includes \(w=0\).

The cost for (4) or for one such Fourier contrast, to absolute error \(2^{-b}\), is polynomial in \(D,b,\log(2Nm)\) and the bit lengths of the specified residues. The finite parts use a Legendre symbol or a linear congruence. For the common integral, scale \(x=Jy\); the resulting integrand has magnitude at most \(CH e^{-c(\Re y)^2}\) in a strip of width \(c/(D+1)\), by the same bound. Truncate \(|y|\le C_5\sqrt P\) and use panels of width \(c_5/(D+1)\) inside that strip. Taylor expansion on each panel to degree \(C_6P\) gives geometric error by Cauchy's estimate, enough after summation and the factor \(H\). The coefficients follow from the displayed quadratic, reciprocal, square root and exponential, using scaled panel coordinates and polynomial-bit arithmetic. Concretely, the reciprocal and square-root series are obtained by multiplying formal series and equating coefficients, and the exponential series by differentiating it. The initial denominator after scaling satisfies \(A(Jy)/J^2\ge1/2\) on the real line, the degree is \(O(P)\), and the input magnitudes and their reciprocals where needed have \(O(\operatorname{poly}(P,D))\) bits. The series recurrences through this degree require only polynomially many guard bits (an exponential loss in the degree still costs polynomially many bits). This gives \(U_0\) to error \(2^{-b-2}\). For a general explicitly specified table, the remaining cost in (3) includes its finite residue average.

The genuine factor pairs lie in the bins (4) whenever their traces have the prescribed residue. The displaced products enter the same bins. On scales satisfying (1), even a bin containing a genuine pair differs from its computable control by at most the error in (3).

## Comparing nearby product levels

There is a separate smoothness estimate that holds even outside (1). Freeze \(H,J,k,D\) and a bounded complex multiplier of \((h,j)\) of modulus at most one. Write \(S_T\) for the resulting sum at product level \(T=N,N+ak,N-ak\), using displacement \((T-hj)/k\), with \(a\) an integer. These three levels use the same pairs \(h,j\). If a multiplier uses a reference phase or a table in the displacement, translate its argument back to the original \(t\) before comparing. Then
\[
            |S_{N+ak}+S_{N-ak}-2S_N|
            \le C_7(D+1)^2a^2/H.                                    \tag{5}
\]
To see this, replace \(t\) by \(t+s\) in the weight. Its second derivative in \(s\) is bounded in absolute value by \(C_8(D+1)^2/H^2\) times the Gaussian with the two squares involving \(t+s\) halved in the exponent. This follows from Cauchy–Schwarz applied to \((h+t+s)+D^2(t+s)\). Summing the halved Gaussian along each original \(h\)-progression costs \(O((1+H/k)e^{-\pi j^2/J^2})\), uniformly in \(s\), since the quadratic coefficient in \(h\) is independent of \(s\). The total costs \(O(H)\). Twice integrating this derivative bound proves (5). Thus the centered comparison is small for the **complete** readings; a supplied factorization of either neighbor only identifies that neighbor's own zero-displacement terms.
