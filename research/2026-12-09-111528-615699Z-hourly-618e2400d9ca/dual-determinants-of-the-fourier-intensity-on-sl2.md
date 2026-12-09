# Dual determinants of the Fourier intensity on SL₂

Let \(n>1\) be odd, \(M=n^2\), and \(G\) a symmetric integral matrix of rank \(R\ge1\) with determinant a unit modulo \(M\). Assume \(Q(x)=x^tGx\) represents \(1\bmod M\). Write \(D(f)=f^tG^{-1}f\), \(B(x,y)=x^tGy\), and \(S(d)=\{x\bmod d:Q(x)=1\}\) for \(d\mid M\). The Fourier intensity of \(S(M)\) is the probability measure
\[
 \Pr(f)=\frac{\left|\sum_{x\in S(M)}e_M(f^t x)\right|^2}{M^R |S(M)|},
 \qquad e_m(t)=\exp(2\pi i t/m).
\]
Define \(F_n(u)=\sum_{z^2=1\bmod M}e_M(uz)\). Fourier orthogonality gives a probability law \(\Pr(U=u)=|F_n(u)|^2/(M\,2^{\omega(n)})\). The full centered scalar satisfies
\[
                          D(f)\ \overset{\rm law}= U^2\bmod M.               \tag{1}
\]
This extends the [binary conic identity](centered-dual-norms-and-projections-of-conic-fourier-intensity.md) to every regular rank. For \(R=1,\ G=(1)\), the frequency itself has precisely the displayed law of \(U\).

## Projections and unit characters

Suppose \(d\mid M\) and every prime of \(n\) divides \(M/d\). Then \(f\bmod d\) has the law of \(uGX\), where \(u\bmod d\) is uniform and \(X\) is independently uniform on \(S(d)\). Indeed, at a character \(t\bmod d\) put \(a=(M/d)t\bmod M\). Orthogonality identifies its expectation with the fraction of \(x\in S(M)\) for which \(x+a\in S(M)\). Their midpoint \(s=x+a/2\) satisfies \(B(s,a)=0\) and \(Q(s)=1-Q(a)/4\). The latter value is \(1\) modulo every prime of \(n\), hence has a unit square root \(c\bmod M\) by odd-prime lifting and CRT. Substitution \(s=cY\) identifies the numerator with the count of \(Y\in S(M)\) satisfying \(B(Y,t)=0\bmod d\). Reduction from \(S(M)\) to \(S(d)\) has constant fibers, since the gradient is primitive locally at every norm-one point and each further prime-power digit gives \(p^{R-1}\) lifts. Omitted prime components contribute a common factor. Averaging over \(u\) gives exactly the same character at \(uGX\). In particular the projected scalar has the law of a uniform square modulo \(d\).

For any unit \(h\bmod M\), completing the square in all \(R\) frequency coordinates yields
\[
 \mathbb E e_M(hD(f))=\frac{1}{n^R |S(M)|}
       \sum_{x,y\in S(M)} e_M\!\left(-\frac{Q(x-y)}{4h}\right).
\]
The unshifted Gauss sum is \(n^R\): write \(f=f_0+nv\) with \(f_0,v\bmod n\). Summing \(v\) kills every class except \(f_0=0\), by invertibility of \(2hG^{-1}\bmod n\). To do the \(y\) sum, fix \(x\in S(M)\) and a unit \(t\bmod M\). Tangent lifts of a point \(y_0\in S(n)\) contribute to \(\sum_y e_M(tB(x,y))\) only if \(B(x,\cdot)\) annihilates the kernel of \(B(y_0,\cdot)\bmod n\). The latter functional is surjective, since \(B(y_0,y_0)=1\). Thus \(x\bmod n\) is a scalar multiple of \(y_0\); taking norms gives a multiplier of square one. The surviving base points are exactly \(y_0=z x\bmod n\) with \(z^2=1\bmod n\). They are distinct by pairing with \(x\). Each \(z\) lifts uniquely to a sign \(\widehat z^2=1\bmod M\), and the representative \(\widehat z x\) shows that the common phase on its \(n^{R-1}\) lifts is \(e_M(t\widehat z)\). Consequently
\[
 \sum_{y\in S(M)}e_M(tB(x,y))=n^{R-1}F_n(t),\qquad
 \mathbb E e_M(hD(f))=\frac1n e_M\!\left(-\frac1{2h}\right)F_n\!\left(\frac1{2h}\right).
\]
The second identity uses \(Q(x-y)=2-2B(x,y)\). Its right side is independent of the rank and of \(G\).

## All local characters and the determinant form

For each full prime-power component \(P=p^{2e}\) of \(M\), write \(c=M/P\). The character factorization takes the local frequency to \(f_P=c^{-1}f\bmod P\). The \(f_P\) are independent draws from the corresponding local sphere intensities, because both the sphere and its Fourier amplitude factor over CRT. The same assertion holds for \(U_P=c^{-1}U\bmod P\) from the rank-one sphere of signs. A global scalar character \(e_M(hD(f))\) uses local modulation \(ch\bmod P\) on \(D(f_P)\), and likewise for \(U_P^2\). At a unit modulation the preceding unit formula is identical for both spheres. When \(p\mid ch\) the character factors through \(P/p\); the projection already proved gives the uniform-square law there for both spheres, including the trivial character. Thus every scalar character agrees, proving (1).

In particular let \(S(M)=\mathrm{SL}_2(\mathbb Z/M)\), take its four matrix entries as coordinates, and pair matrices by \(\operatorname{tr}(f^t x)\). The quadratic form \(Q(x)=\det x\) has invertible Gram matrix over this odd modulus. In row order \((a,b,c,d)\) its only nonzero entries are \(G_{14}=G_{41}=1/2,\ G_{23}=G_{32}=-1/2\), using modular halves. Integral representatives of these entries suffice. Thus \(G^{-1}=4G\), and the full Fourier-intensity matrix has
\[
                             4\det f\ \overset{\rm law}=U^2\bmod M .
\]
For the allowed \(d\) above, the entire matrix \(f\bmod d\) is distributed as a uniform scalar times an independent uniform \(\mathrm{SL}_2(\mathbb Z/d)\) matrix: in these coordinates \(2GX=X^{-t}\). A physical determinant-minus-one graph from the [primitive Hurwitz-frame law, Section 3](metacommutation-and-the-real-companion-class-diagonal.md) becomes a uniform special linear matrix by multiplication by \(\operatorname{diag}(1,-1)\). At physical modulus \(M\), taking \(x=I\) and \(t=2\) in the fixed-point formula gives \(\mathbb E e_M(\operatorname{tr} X)=F_n(2)/|\mathrm{SL}_2(\mathbb Z/n)|\), since the reduction fibers have \(n^3\) points. This identifies the physical mean and its normalization. Sampling the full Fourier-intensity matrix or its full centered determinant requires an additional source.
