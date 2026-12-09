# An arbitrary reference phase for the full displacement line

Let \(N\ge3\) be odd, \(k=2^e\) the least power of two at least \(\sqrt N\), \(D\ge1\) an integer, and \(z,\eta\) public rationals. Write \(e(u)=\exp(2\pi i u)\). At any absolute precision \(2^{-b}\), \(b\ge1\), the sum
\[
 S_D(z,\eta)=
 \sum_{\substack{h,j\in\mathbb Z\\hj\equiv N\bmod k}}
 \exp\!\left[-\frac{\pi}{N}\big((h+t)^2+j^2+D^2t^2\big)\right]
 e(hz+\eta t),\qquad t=(N-hj)/k ,
\]
is deterministically computable in
\[
 O(\sqrt k)\operatorname{poly}\big(D,b,\log N,
             \operatorname{bits}(z),\operatorname{bits}(\eta)\big)
\]
bit operations. The polynomial depends on the **numerical value** of \(D\). The bound applies even when the phase is far from every fraction of small denominator. At \(\eta=0\), or for an average of a small dyadic group of phases, direct modular completion gives the sharper prices in the companion note. [Summing a full line of displaced factor readings](summing-a-full-line-of-displaced-factor-readings.md)

## A finite set of full Gaussians

Use \(x=h/k,\ y=j/k,\ c=N/k^2\in(1/4,1]\) and \(w=c-xy\). The absolute weight is
\[
 F(x,y)=\exp[-\pi\{(x+w)^2+y^2+D^2w^2\}/c].
\]
Set \(g(x,y)=\exp[-\pi(x^2+y^2)/(16c)]\) and \(Q=F/g\). There are absolute positive constants \(a_0,a_1,A\) such that
\[
 |Q(x+iu,y+iv)|\le A e^{-a_1(x^2+y^2)}
 \quad (x,y\in\mathbb R,\ |u|,|v|\le a_0/(1+D)).
 \tag{1}
\]
Indeed \(|\Im w|\le (|x|+|y|)a_0/(1+D)\). On putting \(s=\Re w\), the positive real squares include \((x+s)^2+D^2s^2\ge x^2/2\) and \(y^2\). The imaginary parts subtract at most \(C a_0^2(1+x^2+y^2)\) inside the braces. Dividing by \(g\) subtracts at most \((x^2+y^2)/16\) there. These estimates prove (1) by taking \(a_0\) small. They also give absolute convergence of the original sum.

Take \(L=b+\lceil\log_2(2Nk(1+D))\rceil+10\), an integer \(R=\lceil C_1\sqrt L\rceil\) and period \(P=4R\). Periodize \(Q\) by summing its translates by \(P\mathbb Z^2\), obtaining \(Q_P\). Bound (1) gives a uniform absolute bound on this periodic function throughout the strip. On \([-R,R]^2\) all translated copies other than the original contribute \(O(e^{-c_1 R^2})\). Outside this square \(Q_P\) is bounded and both \(g\) and \(F\) have Gaussian tails. Comparing sums on the grid \(k^{-1}\mathbb Z^2\) with one-dimensional Gaussian integrals in each coordinate gives
\[
 \sum_{h,j\in\mathbb Z}|F(h/k,j/k)-g(h/k,j/k)Q_P(h/k,j/k)|
 \le C k^2 e^{-c_2 R^2}.
 \tag{2}
\]
A polynomial in \(R\) can be absorbed by decreasing \(c_2>0\). Thus periodization is valid even for lattice points outside the box of approximation.

By shifting both Fourier contours inside the strip, the coefficients of \(Q_P\), in the basis \(e((r x+s y)/P)\), satisfy
\[
 |a_{rs}|\le C \exp[-c_3(|r|+|s|)/((1+D)P)] .
\]
Take \(|r|,|s|\le J=\lceil C_2(1+D)P L\rceil\). The sum of discarded moduli is at most \(C((1+D)P)^2\exp[-c_3 J/((1+D)P)]\), and the total mass of \(g\) on the grid is \(O(k^2)\). Increasing the absolute constants in \(R,J\) makes (2) and the mode truncation each cost at most \(2^{-b-4}\) in the original sum.

Compute the coefficients by a discrete Fourier average on an equispaced grid of side \(4J+4\) in each coordinate over one period. The aliasing error for the entire retained list is bounded by the same exponential Fourier tail since the retained residue classes in the sampling grid are distinct. For each sampled value in \([-P/2,P/2]^2\), it suffices to include the translates indexed by \(\{-1,0,1\}^2\), by (1). The omission error is \(O(e^{-c_4 P^2})\) per grid value. Choose \(C_1,C_2\) sufficiently large to absorb the \(O(k^2(1+J)^2)\) amplification of an individual coefficient error. Elementary evaluation of the real exponentials and Fourier phases to \(C_3 L\) bits suffices. Even direct discrete Fourier summation costs \(\operatorname{poly}(D,L)\). This approximates \(F\), in summed absolute error, by a polynomial number of linear characters times the single Gaussian \(g\).
 
## Resolving the congruence

Put \(M=2^{\lceil e/2\rceil}\), \(C=k/M\), so \(C\mid M\). For every odd \(h_0\bmod M\) take \(j_0=Nh_0^{-1}\bmod M\), using representatives in \([0,M)\). The points in this part of the hyperbola have \(h=h_0+M u,\ j=j_0+M v\) and satisfy precisely
\[
 h_0v+j_0u\equiv (N-h_0j_0)/M\pmod C .
\]
The \(Muv\) term vanishes modulo \(C\). Choose \(v_0\equiv h_0^{-1}((N-h_0j_0)/M)\pmod C\) and \(\beta\equiv-h_0^{-1}j_0\pmod C\). Taking \(u=n_1,\ v=v_0+\beta n_1+C n_2\) with \(n\in\mathbb Z^2\) gives this class once per point. For \(C=1\) use \(v_0=\beta=0\). The coordinates satisfy \((h,j)^{\mathsf T}=B(n+a)\) for a nonsingular integral matrix \(B\) and rational \(a=B^{-1}(h_0,j_0+Mv_0)^{\mathsf T}\), all of bit size \(O(\log N)\).

For each Fourier mode the remaining phase is
\[
 e(\eta N/k)\,e\big(-\eta h j/k+h z+(r h+s j)/(kP)\big).
\]
Thus the exact phase \(\eta t\) enters as a quadratic polynomial regardless of its oscillation. Each modal sum on this class, up to \(e(\eta N/k)\), is
\[
 \Theta(\tau;a,d)=\sum_{n\in\mathbb Z^2}
 \exp\!\left(\pi i(n+a)^{\mathsf T}\tau(n+a)
               +2\pi i(n+a)^{\mathsf T}d\right).
 \tag{3}
\]
Here \(\tau=X+iY\) is symmetric with rational real and imaginary parts, \(Y=B^{\mathsf T}B/(16N)\) is positive definite, \(X=B^{\mathsf T}\left(\begin{smallmatrix}0&-\eta/k\\-\eta/k&0\end{smallmatrix}\right)B\), and \(d=B^{\mathsf T}(z+r/(kP),s/(kP))^{\mathsf T}\) is real rational. Their bit lengths are polynomial in the input and in \(\log(2J)\).

## A polynomial-bit evaluation of (3)

For any such rational input of total bit length \(\ell\), (3) is computable to \(2^{-b'}\) in \(\operatorname{poly}(\ell+b')\) bit operations. The reduction below only needs the smallest eigenvalue of the final \(Y\) to be bounded below. Kieffer also gives a polynomial-bit reduction to an explicitly \(\varepsilon\)-enlarged genus-two fundamental domain. [Kieffer, Theorem 4.3](https://arxiv.org/pdf/2010.10094#page=24)

An integral unimodular change \(n=U m\) replaces \(\tau,a,d\) by \(U^{\mathsf T}\tau U,U^{-1}a,U^{\mathsf T}d\). For an integral symmetric \(S\), replace \(\tau\) by \(\tau-S\), and \(d\) by \(d+Sa+\operatorname{diag}(S)/2\), with multiplier \(e(-(a^{\mathsf T}Sa+a^{\mathsf T}\operatorname{diag}(S))/2)\). This follows from \(n^{\mathsf T}Sn\equiv n^{\mathsf T}\operatorname{diag}(S)\pmod2\). The parameter \(a\) may be reduced modulo \(\mathbb Z^2\) by reindexing. Reducing \(d\) by an integer vector \(l_0\) supplies the multiplier \(e(a^{\mathsf T}l_0)\).

First change the basis so that, writing \(Y=\left(\begin{smallmatrix}A&B_0\\B_0&E\end{smallmatrix}\right)\), one has \(|B_0|\le A/2\) and \(E\ge 3A/4\). Subtract a nearest integer multiple of the first basis vector from the second in the \(Y\)-metric. If the new second squared length is less than \(3A/4\), swap the two vectors and repeat. Every swap reduces the first squared length by a factor \(3/4\) or better. A common denominator of the input \(Y\) bounds all its positive integral-vector squared lengths away from zero by the reciprocal of that denominator. Both basis-vector squared lengths stay below the larger initial one. This proves polynomial cost in the initial bit length for binary reduction, including the unimodular substitutions. Translate \(X\) into the entrywise interval \([-1/2,1/2]\) by the symmetric shift above.

If \(A\ge1/2\), stop. Otherwise put \(\tau=\left(\begin{smallmatrix}u&v\\v&w\end{smallmatrix}\right)\) and perform Poisson summation on the first integer in (3). The exact multiplier and new data are
\[
 \frac{e(a_1d_1)}{\sqrt{-iu}},\qquad
 \tau'=\begin{pmatrix}-1/u&v/u\\v/u&w-v^2/u\end{pmatrix},\quad
 a'=(-d_1,a_2)^{\mathsf T},\qquad d'=(a_1,d_2)^{\mathsf T}.
 \tag{4}
\]
Use the square root with positive real part. To verify (4), hold \(y=n_2+a_2\) fixed. The Fourier transform of the first-variable Gaussian at the integer \(h\) contains \(\exp[-\pi i(h-d_1-vy)^2/u]\), and the translated lattice supplies \(e(ha_1)\). Expansion gives the formula. Here \(\det\Im\tau'=\det Y/|u|^2\), and \(|u|^2\le1/2\) by the two bounds on its components. Repeat the basis reduction and translation after (4).

For the termination bound let \(H\ge1\) clear all denominators of the original matrix \(\tau_0\), with \(\log(2H)=O(\ell)\). Each basis change, translation and partial inversion acts by an integral symplectic matrix with blocks \(A_1,B_1,C_1,D_1\) through
\[
 \tau'=(A_1\tau_0+B_1)(C_1\tau_0+D_1)^{-1},\qquad
 \det\Im\tau'=\frac{\det\Im\tau_0}{|\det(C_1\tau_0+D_1)|^2}.
\]
The generators here are block-diagonal \((U^{\mathsf T},U^{-1})\), translation with upper-right block \(-S\), and exchange of the first coordinate with its dual using \(A_1=D_1=\operatorname{diag}(0,1)\), \(C_1=-B_1=\operatorname{diag}(1,0)\). The determinant identity holds for these three substitutions by direct calculation. Products telescope because the matrices \(C_1\tau+D_1\) multiply under composition.

Write \(G=H(C_1\tau_0+D_1)\). Its determinant is a nonzero Gaussian integer. Thus \(\det\Im\tau'\le H^4\det\Im\tau_0\). The determinant never decreases during the algorithm, so at most \(4\log_2 H\) partial inversions can occur. Monotonicity also gives \(|\det G|\le H^2\). Consequently every entry of \(\tau'\), which is an entry of \(H(A_1\tau_0+B_1)\operatorname{adj}(G)/\det G\), has real and imaginary denominators dividing the positive integer \(|\det G|^2\le H^4\).

At a reduced step \(A\ge H^{-4}\) and \(\det Y\ge A^2/2\). Moreover \(E=(\det Y+B_0^2)/A\) and \(X\) has bounded entries after translation. These inequalities and the upper bound on \(\det Y\) give \(O(\ell+1)\)-bit reduced matrices. Formula (4) preserves a polynomial bit bound before the next reduction, since \(\Im u=A\ge H^{-4}\). Within one reduction the squared lengths and all nearest-integer multipliers have polynomial bit lengths by the bounds for binary reduction above. The products of the polynomially many integer substitutions still have polynomial bit length. The updates of the two characteristics use these integer matrices and half-integers and keep their reduced representatives at polynomial bit length.

At termination the least eigenvalue of \(Y\) is at least \(A/4\ge1/8\) by the two reduced-basis inequalities. Reduce \(a\) into a centered unit square. The sum of absolute term sizes over \(\|n\|_\infty>T\) is \(O(e^{-c_5T^2})\). The product of the moduli of the multipliers equals \((\det Y_{\rm final}/\det Y_{\rm initial})^{1/4}\le H\). Taking \(T=C\sqrt{b'+\log(2H)+1}\) suffices. All phases can be reduced modulo their periods by exact rational arithmetic. Compute the elementary exponentials and square roots to \(b'+\operatorname{poly}(\ell+\log(2+b'))\) bits, allowing guard bits for the number of terms, the accumulated multipliers and their polynomial-bit arguments. Their product and the truncated sum have the required absolute precision. This proves the claim for (3).

There are \(O(\sqrt k)\) residue classes and \((2J+1)^2\) modal sums per class. The Fourier coefficients are bounded by an absolute constant, and each unweighted modal sum has modulus at most the \(O(k^2)\) total broad Gaussian mass. Guard bits of order \(O(L+\log(2J))\) suffice when combining the evaluated terms and their coefficient approximations. Together with (2) this proves the stated price. Since \(k\asymp\sqrt N\), its explicit leading enumeration is of size \(N^{1/4}\). The estimate concerns an individual complex reading. Isolating the zero-displacement coefficient across reference phases is a separate summation problem.
