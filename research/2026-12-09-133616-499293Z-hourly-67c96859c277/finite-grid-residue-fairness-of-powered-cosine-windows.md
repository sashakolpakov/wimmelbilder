# Residue fairness of a powered cosine window on a finite grid

Let \(D\ge1\) be odd, \(m\ge1\) an integer, \(a\ge2\) an integer, and \(|\eta|<1/2\). Give the centered integers \(-(D-1)/2\le x\le(D-1)/2\) probabilities proportional to
\[
                 w(x)=\cos^{2m}\!\left(\frac{\pi(x+\eta)}D\right).
\]
Write \(U_a\) for the uniform distribution on \(\mathbb Z/a\mathbb Z\). Uniformly in all these parameters,
\[
 \operatorname{TV}(x\bmod a,U_a)
 \le \min\!\left\{1,
       16\exp\!\left(-\frac{D^2}{3a^2m}\right)+36\,2^{-m}\right\}.
 \tag{1}
\]
The two terms account for the central Fourier frequencies and the finite window's boundary. The second cannot simply be discarded: at fixed small \(m\), the boundary produces algebraic Fourier tails.

This is a uniformity certificate, not a sampler for an unknown factor-dependent coordinate. In particular, it does not assert that \(x\bmod a\) is independent of the signed displacement \(x\), or of any other function of that same draw. The distinction matters when using local cosine laws in a joint-output source. [Warm coarse joint digits](warm-coarse-joint-digits-from-prime-bands.md)

The proof was developed in the ROOT discussion and independently compared with the coarse-modal and warm-source reviewers. It uses only symbolic estimates.

## The exact transform

Extend \(f(y)=\cos^{2m}(\pi(y+\eta)/D)\) by zero outside \(|y+\eta|\le D/2\). Because \(D\) is odd and \(|\eta|<1/2\), its integer support is exactly the displayed centered grid. With \(\widehat f(\xi)=\int_{\mathbb R}f(y)e^{-2\pi i\xi y}\,dy\),
\[
 \widehat f(\xi)=I\,e^{2\pi i\xi\eta}R_m(D\xi),\qquad
 I=\widehat f(0)=D\binom{2m}{m}4^{-m},
 \tag{2}
\]
where, with removable singularities filled in,
\[
 R_m(z)=\frac{\Gamma(m+1)^2}
                  {\Gamma(m+1+z)\Gamma(m+1-z)}
       =\frac{\sin\pi z}{\pi z}
          \prod_{j=1}^m\frac{j^2}{j^2-z^2}.
 \tag{3}
\]
For completeness, put \(I_m(z)=\int_{-\pi/2}^{\pi/2}\cos^{2m}t\,e^{-2izt}\,dt\). The function and its first derivative vanish at the endpoints for \(m\ge1\), and
\((\cos^{2m}t)''=2m(2m-1)\cos^{2m-2}t-4m^2\cos^{2m}t\). Two integrations by parts give
\[
 I_m(z)=\frac{m(2m-1)}{2(m^2-z^2)}I_{m-1}(z),
 \qquad I_0(z)=\frac{\sin\pi z}{z}.
\]
Dividing by the same recursion at zero proves the product in (3); the gamma form follows from the reflection formula and the gamma recurrence. Thus no integral-table evaluation is required. The zero extension is continuously differentiable, and (3) has an integrable \(O(|z|^{-2m-1})\) tail, so the Poisson sums used below converge absolutely.

## Central frequencies and the boundary tail

For \(0\le z\le m\), both gamma arguments are positive. The identity
\(\psi'(v)=\sum_{j\ge0}(v+j)^{-2}\ge1/v\) implies
\[
 \begin{aligned}
 -\log R_m(z)
 &=\int_0^z\int_{m+1-t}^{m+1+t}\psi'(v)\,dv\,dt\\
 &\ge\frac{z^2}{m+1+z}\ge\frac{z^2}{3m}.
 \end{aligned}
 \tag{4}
\]
Also \(R_m\) is positive and decreasing on \([0,m+1)\). Set
\[
                  r_m=R_m(m)=\binom{2m}{m}^{-1}.
\]
On \([m,m+1]\), therefore, \(|R_m|\le r_m\). For \(z\ge m+1\), reflection gives the decreasing majorant
\[
 |R_m(z)|\le G_m(z):=
   \frac{(m!)^2\Gamma(z-m)}{\pi\Gamma(z+m+1)}
   =\frac{(m!)^2}{\pi\prod_{j=-m}^{m}(z+j)}.
 \tag{5}
\]
It satisfies \(G_m(m+1)=r_m/[\pi(2m+1)]\). Since
\(-G_m'(z)/G_m(z)\ge(2m+1)/(z+m)\),
\[
 \int_{m+1}^{\infty}G_m(z)\,dz
 \le\frac{2m+1}{2m}G_m(m+1)
 =\frac{r_m}{2\pi m}.
 \tag{6}
\]
Join the constant majorant \(r_m\) on \([m,m+1]\) to \(G_m\) afterwards. This joined function is nonincreasing, has height \(r_m\), and has integral at most \((1+1/(2\pi m))r_m\). Consequently, on any positive grid of step \(\delta\ge1\), the sum of its values at the grid sites at least \(m\) is at most \(3r_m\). Finally,
\[
 r_m\le(2m+1)4^{-m}\le\tfrac32\,2^{-m}.
 \tag{7}
\]
The first inequality uses that the largest of the \(2m+1\) binomial coefficients is central; the second follows by induction from \(m=1\).

If \(\delta\ge\sqrt m\), (4) bounds the remaining positive grid sites by
\[
 \sum_{j\ge1}\exp\!\left(-\frac{\delta^2j^2}{3m}\right)
 \le\frac{\exp(-\delta^2/(3m))}{1-e^{-1}}.
\]
Here \(j^2\ge1+3(j-1)\), and \(\delta^2/(3m)\ge1/3\). Together with (5)–(7), this gives
\[
 \sum_{j\ge1}|R_m(\delta j)|
 \le\frac{e^{-\delta^2/(3m)}}{1-e^{-1}}
        +\frac92\,2^{-m}.
 \tag{8}
\]

## Normalization and all residue classes together

Assume first that \(\delta=D/a\ge\sqrt m\). Then \(D\ge2\sqrt m\). The interval \(|x+\eta|\le D/(4\sqrt m)\) has length at least one and contains at least \(D/(4\sqrt m)\) integers. On it,
\[
 \cos^{2m}\!\left(\frac{\pi(x+\eta)}D\right)
 \ge\cos^{2m}\!\left(\frac{\pi}{4\sqrt m}\right)\ge\frac12.
\]
The last inequality follows because \(\log(\cos t)/t^2\) decreases for \(0<t\le\pi/4\); its derivative has the sign of \(-t\tan t-2\log\cos t\le0\). Hence the discrete normalizer \(Z=\sum_x f(x)\) obeys
\[
                 Z\ge\frac{D}{8\sqrt m},\qquad I\le\frac D{\sqrt m},
                 \qquad I/Z\le8.
 \tag{9}
\]
For the second inequality, \(b_m=\binom{2m}{m}4^{-m}\le1/\sqrt{m+1}\) follows by induction from \(b_m/b_{m-1}=(2m-1)/(2m)\).

Let \(\phi_k=\mathbb E e^{2\pi i kx/a}\). Fourier inversion on \(\mathbb Z/a\mathbb Z\), followed by Poisson summation, gives
\[
 \begin{aligned}
 \operatorname{TV}(x\bmod a,U_a)
 &\le\frac12\sum_{k=1}^{a-1}|\phi_k|\\
 &\le\frac1{2Z}\sum_{\ell\in\mathbb Z:\,a\nmid\ell}
                       |\widehat f(\ell/a)|\\
 &\le\frac IZ\sum_{j\ge1}|R_m(Dj/a)|.
 \end{aligned}
 \tag{10}
\]
All nonzero residue frequencies and their integer aliases are thus bounded on one grid of step \(D/a\); there is no additional factor \(a\). The phases involving \(\eta\) have modulus one. Equations (8)–(10), with \(8/(1-e^{-1})<16\), prove (1) in this case. If \(D/a<\sqrt m\), the first term on the right of (1) already exceeds one, so the assertion follows from \(\operatorname{TV}\le1\).

## Binary parameters and the endpoint limitation

For any integer accuracy request \(b\ge0\), the sufficient conditions
\[
            m\ge b+6,\qquad D^2\ge3a^2m(b+6)
 \tag{11}
\]
make the right side of (1) at most \(2^{-b}\). Indeed, \(e^{-v}\le2^{-v}\) for \(v\ge0\), and \(16/64+36/64<1\). These inequalities can be checked with integer arithmetic polynomial in the bit lengths of \(D,a,m,b+1\). The proof does not require numerically expanding the length-\(m\) product (3), constructing a length-\(D\) table, or evaluating an exponentially tiny bound to that many ordinary fractional bits. It supplies a certificate once the parameters are available; it supplies no factorization of a hidden \(D\).

To see why a central Gaussian estimate alone is false, take \(m=1\), \(a=2\), \(\eta=0\), and odd \(D\ge3\). Three finite geometric sums give
\[
 \mathbb E(-1)^x
   =\frac{(-1)^{(D-1)/2}}D\left(1-\sec\frac\pi D\right),
 \qquad
 \operatorname{TV}(x\bmod2,U_2)
   =\frac{\sec(\pi/D)-1}{2D}
   \sim\frac{\pi^2}{4D^3}.
 \tag{12}
\]
Thus fixed small powers really do retain a finite-endpoint tail. Conversely, (11) gives exponentially fine marginal residue fairness once both the power and the ratio \(D^2/(a^2m)\) are sufficiently large. No independence of this residue from another output of the same sample follows from that marginal statement.
