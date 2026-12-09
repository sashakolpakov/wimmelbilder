# Summing a full line of displaced factor readings

Let \(N\ge3\) be odd, \(X=\sqrt N\), and \(k\) the least power of two at least \(X\). Thus \(X\le k<2X\). Fix an integer \(D\ge1\), a rational label \(z\), \(e(u)=\exp(2\pi i u)\), and a precision \(b\ge1\). The following full line of displacement coefficients is computable to absolute error \(2^{-b}\) in bit work polynomial in \(D,b,\log N\) and the bit length of \(z\):
\[
 S_D(z)=\sum_{\substack{h,j\in\mathbb Z\\ hj\equiv N\bmod k}}
   \exp\!\left[-\frac{\pi}{N}\{(h+t)^2+j^2+D^2t^2\}\right]e(hz),
 \qquad t=\frac{N-hj}{k}.                                      \tag{1}
\]
This sums all integer \(h\) at the specified \(k\). The part at \(t=0\) contains every ordered factor pair without a guess for either coordinate. If \(N=pq\) with distinct primes, then multiplying (1) by \(e^{2\pi}/2\) and subtracting the explicit \(h=\pm1,\pm N\) contributions **of its \(t=0\) part** leaves, in that part,
\[
 e^{-\pi(q-p)^2/N}\{\cos(2\pi pz)+\cos(2\pi qz)\}.
\]
Other terms in (1) have \(t\ne0\). Their treatment is the remaining requirement for using this coefficient to factor. The evaluation combines the displaced power identity with Fourier completion of a smooth weight on a modular hyperbola. [Displaced power coefficient](factor-frequency-in-a-displaced-gaussian-power-reading.md) · [Dyadic modular-hyperbola completion](matching-two-computable-modular-hyperbola-readings.md)

## Derivation from the two Gaussian measurements

Use the first weight \(W_1(m,j)=\exp[-\pi(m^2+j^2/2)/N]\) and the second \(W_2(u,v)=\exp[-\pi(D^2u^2+(v+k)^2/2)/N]\). In each series give the index pair the two linear marks and product phase from the displaced-power formula. Multiply the first series by the conjugate of the second. Taking harmonic \(N\) in the product phase and displacement \((h,k)\) in the linear marks imposes
\[
 u=m-h,\qquad v=j-k,\qquad mj-uv=N.
\]
Writing \(t=u\) gives \(hj+kt=N\), \(m=h+t\). The two half weights in \(j^2\) combine to give (1) after summing displacements with the mark \(e(hz)\). The Gaussian series are absolutely convergent, also after summing the displacements. The target portion in (1) is the original \(mj=N\) contribution at \(u=0\). A reference record with \(v=0\) would require \(j=k\) and \(k\mid N\), impossible here. The reference's center was chosen to retain both original orientations with equal weights.

## Computing the whole line

Put \(A=X/k\in(1/2,1]\), and define a dimensionless weight on the plane
\[
 F(x,y)=\exp[-\pi\{(x+w)^2+y^2+D^2 w^2\}],\qquad w=A(1-xy).
\]
Thus the weight in (1) is \(F(h/X,j/X)\). For a function \(F\) use the Fourier transform \(\widehat F(u,v)=\int F(x,y)e(-ux-vy)\,dx\,dy\). Splitting the two integer sums into residue classes modulo \(k\), followed by ordinary Poisson summation on each class, gives
\[
 S_D(z)=\frac{X^2}{k^2}
 \sum_{a,b'\in\mathbb Z} K_k(a,b'N)\,
     \widehat F\!\left(X(a/k-z),Xb'/k\right),\qquad
 K_k(a,c)=\sum_{r\bmod k}^{*} e((ar+c r^{-1})/k).                 \tag{2}
\]
The unit condition follows from the oddness of \(N\). The label merely translates one frequency center. The number of retained modes is uniform in that center.

Here is an explicit analytic bound for the completion. At \(x=x_0+i u,y=y_0+i v\) with \(|u|,|v|\le c_0/D\), one has \(|\Im w|\le(c_0/D)(|x_0|+|y_0|)\). For all real \(s\),
\((x_0+s)^2+D^2s^2\ge x_0^2/2\). Apply this with \(s=\Re w\); the imaginary parts in the three quadratic terms lose at most \(C c_0^2(1+x_0^2+y_0^2)\). For a small absolute \(c_0>0\), this proves the uniform bound
\[
 |F(x,y)|\le C e^{-c_1(x_0^2+y_0^2)} .
\]
Shift the two contours separately by \(\pm c_0/D\) in the direction giving damping. The resulting Fourier bound is \(C\exp[-2\pi c_0(|u'|+|v'|)/D]\) at real frequencies \((u',v')\). The elementary estimate \(|K_k|\le k\) and frequency spacing \(X/k>1/2\) show that it suffices to keep \(|u'|,|v'|\le C_2 D P\), with \(P=b+\lceil\log_2(2N D)\rceil+10\). Choosing a sufficiently large absolute \(C_2\) gives tail error below \(2^{-b-2}\).

Each retained Fourier integral can be computed to \(2^{-C_3P}\) in polynomial work in \(D,P\). Truncate its real coordinates at \(R=C_4\sqrt P\) using the Gaussian bound. On complex polydisks of radius \(c/[D(1+P)]\) about the real square the modulation \(e(-u'x-v'y)\) and the weight are uniformly bounded. Partition the square into panels of side at most one quarter this radius. Integrate the bivariate Taylor polynomial at each panel center, truncating each variable at a sufficiently large constant times \(P\). Cauchy's estimate gives geometric remainder, including after multiplication by the total area. The coefficients are obtained by exponentiating the displayed polynomial and the linear phase as truncated power series. All coefficients may equivalently be computed in local variables scaled by the panel radius. Before scaling, intermediate size and required guard bits are still polynomial in \(D,P\), using the polynomial number of operations, bounded coefficient arguments and the factorial series recurrence for the exponential. The algebraic value \(X=\sqrt N\) and the reduced label and phases require only polynomially many bits. Increasing \(C_3,C_4\) absorbs the mode count and the factor \(k\) from (2).

For clarity, evaluation of \(K_k\) also uses only polynomial bit work. First remove the common power of two of its coefficients and modulus, multiplying by the number of unit lifts. If both coefficients vanish modulo \(k\), the result is \(\varphi(k)\). On the residual modulus \(2^e\) at least one coefficient is odd. With \(s=\lceil e/2\rceil,\ l=e-s\), split each unit as \(r_0+2^s t'\). The inverse is \(r_0^{-1}-2^s t' r_0^{-2}\bmod 2^e\). Summing \(t'\) gives zero unless \(a r_0^2\equiv c\bmod 2^l\), and otherwise gives \(2^l\) times the phase at \(r_0\). For bounded \(e\) use direct summation. For larger \(e\) there is no solution unless both coefficients are odd, and the odd square congruence has at most four roots modulo \(2^l\). Indeed for any root and a fixed odd root their difference and sum have minimum 2-adic valuation one unless the roots coincide up to sign, so the root agrees up to sign modulo \(2^{l-1}\). Enumerating the two lifts at each binary step and testing the square therefore costs \(O(e)\) candidate sets. There are at most eight relevant \(r_0\bmod 2^s\). These are the usual dyadic stationary-phase steps. [Complete-sum derivation for modular product readings](matching-two-computable-modular-hyperbola-readings.md)

## Integrating a further set of reference marks

Multiplying each reference term by a linear character in its first coordinate gives the extra factor \(e(\eta t)\) in (1), with a public choice of sign. For a dyadic integer \(s\ge1\), averaging the \(s\) marks \(\eta=r/s\) imposes \(s\mid t\). The restricted sum has the very same \(F\) on the congruence \(hj\equiv N\bmod ks\). Formula (2) now uses modulus \(ks\) and frequency spacing \(X/(ks)>1/(2s)\), increasing the number of retained modes by at most a polynomial in \(s\). The real and complex estimates are otherwise unchanged, with guard bits for \(s\). Thus the **exactly defined group average** is computable to \(b\) bits at cost polynomial in \(D,s,b,\log N\) and the label bit length. In particular all displacements and this further group of marks can be contracted together at \(L_N[1/4,O(1)]\) whenever their numerical parameters fit that budget. Averaging **all** \(\eta\in[0,1]\) would select exactly \(t=0\).

The residual after the dyadic average has substantial mass at \(z=0\). Here are details in the range \(D,s\le \exp(CQ_N)\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), for fixed \(C\). Take \(\gg D\) disjoint intervals for \(h\) of length \(cX/D\) with centers in \([X,1.2X]\), choosing a sufficiently small absolute \(c>0\). Pair each with a \(j\)-interval of the same length, centered at \(N/h_{\rm center}+4cX/D\). Throughout such a rectangle \(hj-N\) is positive and \(\asymp X^2/D\); the variation from changing either coordinate is smaller than the central offset. All the weights there are bounded below by a positive absolute constant, and \(t\ne0\).

The number of modular hyperbola points \(hj\equiv N\bmod ks\) in each rectangle equals
\[
 \frac{\varphi(ks)|I||J|}{(ks)^2}
       +O\!\left(\sqrt{ks}\log^2(2ks)\right),
\]
where the lengths count integers, on splitting intervals at a wrap if needed. This is the dyadic rectangle estimate by Fourier completion, including the two axes. Here the main term is \(\gg X/(D^2s)\), which dominates the error uniformly in the stated range. The total positive weight of the residual at zero is therefore \(\gg X/(Ds)\). On averaging the squared magnitude of the residual over \(z\bmod1\), Parseval groups equal \(h\). Each group has positive weights, so its square dominates the sum of the individual squares. The same lower bound \(\gg X/(Ds)\) follows. This quantifies the background for this group average. A constant-precision reading of its factor portion still needs additional cancellation. [Rectangle count and related rational frequency controls](affine-cosets-of-product-phase-readings.md)
