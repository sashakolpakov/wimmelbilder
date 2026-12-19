# Balanced weights and simultaneous derivative calibration

**What do the balanced coordinates supply?** Let \(N=pq\) for distinct odd primes, \(A=\mathbb Z/N\mathbb Z\), \(t=2h\ge4\), and \(n=\operatorname{bitlength}(N)\). The balanced prime source supplies signed weights \(w_i=\epsilon_i R_i\), exactly \(h\) of each sign, with \(\sum_iw_i=0\) over \(\mathbb Q\). Here \(R_i=u_i/v\) for \(t-1\) distinct primes \(u_i\), and the reference weight has \(R_t=1\). All \(u_i,v\) are distinct unit primes in \((N/2,N)\), so all denominators are invertible in \(A\). Conditional on the public source transcript, the \(t-1\) private roots \(H_i^2=R_i\) are uniform on the product of their full four-element fibers. Set \(H_t=1\). The source-or-factor cost is \(n^{O(h)}\). The signed sum supplies the all-ones isotropic vector of the rational form \(\sum_iw_i X_i^2\). [Balanced prime coordinates](balanced-prime-coordinate-source.md)

**Which root follows from the lower moments?** Suppose public nodes \(a_1,\ldots,a_t\in A\) have pairwise unit differences and satisfy
\[
 \sum_{i=1}^t w_i a_i^k=0\qquad(0\le k\le t-2).
\]
Put \(P(T)=\prod_i(T-a_i)\), \(V=\prod_{i<j}(a_j-a_i)\), and \(\lambda=\sum_i w_i a_i^{t-1}\). For every polynomial \(G\) of degree at most \(t-1\), the moment identities give \(\sum_iw_iG(a_i)=\lambda[T^{t-1}]G\). Taking \(G=P/(T-a_i)\) gives \(w_iP'(a_i)=\lambda\) for each \(i\); in particular \(\lambda\) is a unit. Conversely these equations recover all the moments by Lagrange interpolation over \(A\). Multiplying the \(t\) derivative equations yields
\[
 \lambda^t=(-1)^{\binom t2}V^2\prod_i w_i=V^2\prod_iR_i.
\]
Indeed \(\binom{2h}{2}\equiv h\bmod2\). Thus \(C=\lambda^h/V\) is a public square root of \(\prod_iR_i\) even before prescribing a value for \(\lambda\). The private product \(\prod_i H_i\) is uniform on the four roots of that same unit: fixing every private root but one gives a bijection on the remaining fiber. When node selection and admission use only the public transcript and independent coins, conditioning on them preserves the fiber. The gcd comparison with \(C\) splits \(N\) with probability \(1/2\) per admission.

**For four weights, is a second isotropic direction already available?** Take \(w_1=u_1/v,\ w_2=u_2/v,\ w_3=-u_3/v,\ w_4=-1\). Over \(A\), gcd-test the pair sums. None is zero modulo \(N\): the same-sign prime sums have absolute value in \((N,2N)\) before division by \(v\), and opposite signs give nonzero differences smaller than \(N\). Any failed unit test therefore gives a proper factor. On the remaining branch all pair sums are units. Over \(\mathbb Q\) they are nonzero as well.

Translation and unit scaling preserve the three zero moments. Normalize \(a_4=0,\ a_3=1,\ a_2=x\). The linear moment gives \(a_1=-(w_2x+w_3)/w_1\), and the quadratic moment becomes
\[
 w_2(w_1+w_2)x^2+2w_2w_3x+w_3(w_1+w_3)=0.
\]
Write \(\Delta=w_1w_2w_3w_4\). Multiplication by the unit \(w_2(w_1+w_2)\) and completion of the square give the equivalence
\[
 \bigl(w_2(w_1+w_2)x+w_2w_3\bigr)^2=\Delta .
\]
Conversely a supplied square root determines \(x\) by this linear formula. The resulting nodes have pairwise unit differences. Indeed in each residue field \(a_3=1\) and \(a_4=0\); a collision would leave two or three distinct values. Vandermonde inversion on those values using the first three moments would make each value's total weight zero. A singleton contradicts a unit weight, and two pairs contradict unit pair sums. The same argument applies over \(\mathbb Q\).

For the supplied prime ratios \(\Delta=u_1u_2u_3/v^3\) is a rational nonsquare. The rational diagonal form therefore has no totally isotropic plane through \((1,1,1,1)\): an independent vector in such a plane would give the three moments, and the collision argument permits the stated normalization. Modulo \(N\), a root of \(\Delta=R_1R_2R_3\) does exist. Obtaining one by a public computation supplies precisely the private-product comparison above.

**How is the highest moment normalized?** For four nodes a common translation leaves \(\lambda=\sum_iw_i a_i^3\) fixed; scaling all nodes by \(k\) multiplies it by \(k^3\). For fixed weights, normalizing this particular solution to \(\lambda=-1\) by an affine change therefore needs \(k^3=-1/\lambda\). If the construction permits simultaneous square rescaling of every weight, take \(r=-1/\lambda\) and replace \(a_i,w_i\) by \(ra_i,r^{-2}w_i\). This sets the new moment to \(-1\) and also rescales the reference weight; the fixed convention \(R_t=1\) requires the separate cube condition.

**Can polynomial multipliers change the determinant identity?** Suppose \(f=B^2-PM^2\) in \(A[T]\) with \(B(a_i)=0\), \(M_i=M(a_i)\) units, and the signed derivative prescription \(f'(a_i)=w_i^{-1}\). Differentiation gives
\[
 w_iM_i^2P'(a_i)=-1 .
\]
The lower moments now belong to the weights \(w_iM_i^2\), with highest moment \(-1\). Their determinant equation gives the explicit root
\[
 \left(\frac{(-1)^h}{V\prod_iM_i}\right)^2=\prod_iR_i .
\]
For unsigned derivatives \(f'(a_i)=R_i^{-1}\), the same expression squares to \((-1)^h\prod_iR_i\). These are distinct prescriptions. The balanced source proves an acquisition rate for the weights. Applying the signed construction to factoring requires a rate for public separated nodes or calibrated multipliers on those weights, with all failed draws charged. [Simultaneous original anchors](simultaneous-original-anchors.md)
