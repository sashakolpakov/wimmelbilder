# Rational realization of liftable finite isometries and isotropic planes

12 December 2026. For the minimized five-variable form, one extra native digit suffices to convert a compatible system of finite isometries to a single rational isometry of polynomial bit length. This works at arbitrary odd prime powers, with no input factorization. It gives actual rational planes with an exactly uniform prescribed distribution of their reductions at a composite modulus. A supplied root specifies the binary direction of the rational seed. The construction tracks the total determinant, the local coordinates used for the rational approximation and the reduction of the final plane.

## A rational lift by a finite Cayley calculation

Let \(N>1\) be odd, \(k\ge2\), and let \(\mathcal Q\) over \(\mathbb Q\) be diagonal in a known basis integral and invertible at \(N\), with entries
\[
      q_i=N^{w_i}d_i,\qquad w_i\in\{0,1\},\qquad
      d_i\in\mathbb Q^\times\text{ a unit at every }p\mid N .
\]
The dimension is fixed (five in the application). Rational numbers integral at \(N\) may be reduced modulo its powers by inversion of their denominators. The ternary block \(e(2ij+\lambda l^2)\) of the earlier form admits this diagonalization by putting \(i=x+y,\ j=(x-y)/2\).

Suppose \(g\) is an invertible matrix modulo \(N^{k+1}\) satisfying \(g^t\mathcal Q g=\mathcal Q\bmod N^{k+1}\). Suppose \(\det g\bmod N\) is one common sign \(\sigma\in\{1,-1\}\). Then a deterministic polynomial-bit algorithm finds one \(G\in\mathrm{GL}_5(\mathbb Q)\) preserving \(\mathcal Q\) exactly, with \(G,G^{-1}\) integral at all primes of \(N\) and \(G=g\bmod N^k\). Its polynomial bit bound includes \(k\log N\) and the written form and basis. The common sign is necessary: every exact rational orthogonal matrix has determinant \(1\) or \(-1\). The extra digit is real information for a singular integral Gram matrix.

We explain how to choose a rational isometry \(S\) so \(I+S^{-1}g\) is invertible at every native prime. For each diagonal sign matrix \(E\) evaluate \(\det(I+Eg)\) modulo \(N\). At any \(p\mid N\), some sign mask gives a nonzero value. Indeed the determinant as a polynomial in the row signs is multiaffine with constant term one, and its average over the \(2^5\) masks equals one in the odd field. Every successful mask at \(p\) has determinant \(\sigma\). To see this, order the coordinates as the binary scaled block and the unscaled ternary block. Modulo \(p\), \(g\) is block upper triangular and both diagonal blocks are orthogonal for their respective nondegenerate forms. These facts follow from the block Gram identities: the lower-right block is invertible, the lower-left block is zero modulo \(N\), and the binary Gram identity can then be divided by \(N\) at precision \(N^2\). The same assertions apply to \(Eg\). Over a field of odd characteristic, an orthogonal matrix with no eigenvalue \(-1\) has determinant \(+1\), since its eigenvalues other than \(1,-1\) pair with their inverses, including multiplicities. Hence both diagonal blocks of \(Eg\), and so \(Eg\) itself, have determinant \(+1\bmod p\).

Process the masks, partitioning \(N\) into pairwise coprime divisors \(m\), each a product of full prime powers on which one mask succeeds. For a remaining divisor \(n\) and a candidate determinant \(b\), \(\gcd(n,b^{\lceil\log_2(2N)\rceil}\bmod n)\) contains exactly the full prime powers of \(n\) where this mask fails. Its coprime complement receives the mask. The cover above ensures this process exhausts \(N\). A common successful mask can be used directly. When masks differ, ordinary CRT of their entries alone would only give a modular isometry.

Here is a rational way to combine the masks. Choose one fixed diagonal sign matrix \(S_*\) of determinant \(\sigma\). On each stratum \(m\) the desired mask differs from \(S_*\) by an even number of coordinate flips. Pair them. To realize a flip of coordinates \(i,j\) on \(m\) and the identity elsewhere, put
\[
     v=m^3 e_i+(N/m)^3 e_j,\qquad
     R_v(x)=x-2v(v^t\mathcal Qx)/(v^t\mathcal Qv).
\]
Use the exact isometry \(R_v R_{e_i}\). At a prime \(p^h\parallel m\) the \(j\)-coordinate of \(v\) is a unit and its \(i\)-coordinate has valuation \(3h\). The valuations of \(q_i,q_j\) differ by at most \(h\), so the nonzero \(j\)-term dominates in \(v^t\mathcal Qv\) and \(R_v\) reduces to \(R_{e_j}\bmod p\). For instance either off-diagonal correction has valuation at least \(3h-h>0\). The diagonal corrections give the corresponding signs. At \(p^h\parallel (N/m)\) the roles reverse, giving \(R_v=R_{e_i}\bmod p\). This also proves the reflection is defined over \(\mathbb Q\) and integral with integral inverse at every native prime. Multiplying these pair maps and \(S_*\) yields the promised \(S\). Only a bounded number of reflections is used in fixed dimension. It is sufficient to match the masks modulo each prime; one can reduce the resulting actual rational matrix at the full precision.

Set \(g_0=S^{-1}g\) and compute its Cayley parameter
\[
                \bar A=(I-g_0)(I+g_0)^{-1}\pmod {N^{k+1}} .
\]
Multiplying by the invertible \(I+g_0\) on both sides verifies \(\bar A^t\mathcal Q+\mathcal Q\bar A=0\bmod N^{k+1}\). Construct an exact rational skew-adjoint \(A=\bar A\bmod N^k\) as follows. Its diagonal is zero, since \(2q_i\bar A_{ii}=0\bmod N^{k+1}\). For each pair order the indices so \(w_i\ge w_j\), lift \(\bar A_{ij}\) to an integer, and set \(A_{ji}=-(q_i/q_j)A_{ij}\). This is integral at \(N\) and agrees with \(\bar A_{ji}\) modulo \(N^k\), by division of the skew equation by \(q_j\). Thus \(I+A\) is invertible over \(\mathbb Q\) and its determinant is a unit at \(N\): its reduction agrees with \(2(I+g_0)^{-1}\) modulo \(N\). The required output is
\[
                              G=S(I-A)(I+A)^{-1}.
\]
Skew-adjointness proves exact orthogonality, and reduction proves the desired congruence. Gcds, modular inverses and rational matrices in fixed dimensions have polynomial bit size here; the sign patch and the inversion require no maximal order, class group, or factorization oracle.

For the quinary form with two scaled coordinates and three unscaled coordinates, this yields a useful sampling statement. Draw a finite isometry at level \(N^{k+1}\) uniformly in a supplied determinant component \((\delta_2,\delta_3)\) with globally constant product, and apply the algorithm. Its reductions modulo \(N^k\) are uniform on the reductions of exact native integral isometries in that component. The reduction of a uniform finite group element (or a uniform coset) has constant fibers on its image. Every such finite reduction is realized rationally by the construction; every reduction of native integral isometries with the specified components occurs among the one-extra-digit reductions. The rational matrices returned need only have this uniform finite marginal. [Finite isometry groups and uniform planes on a minimized quinary form](https://github.com/sashakolpakov/wimmelbilder/blob/684b9f04e3d6be9a236457c76ecbf444732817ab/research/2026-12-12-004640-544616Z-hourly-2cb97c312f48/finite-isometry-components-and-uniform-planes-on-a-minimized-quinary-form.md).

## A rational plane in a specified native direction

Use the signed conic data of the earlier construction. Here \(N\) is odd nonsquare, \(r,t\) are distinct known primes \(3\bmod8\), coprime to \(N\), in the specified comparable-size pool, and \(e=(N/r)(t/r)\). The odd, positively factored \(s\) is coprime to \(Nrt\), has \((s/r)=(s/t)=1\), and \(rt\) is a square unit at every prime dividing \(s\). In the publicly split ternary coordinates the form is
\[
      Q'=N(ta^2-rb^2)+e(2ij+srt\,l^2).
\]
Supply a root \(X^2=r/t\bmod N\). It can be extended to a root modulo \(D_0=Ns\) by finite-field square rooting, Hensel lifting at the known factors of \(s\), and CRT. Denote the extension by \(\widetilde X\). The conic
\[
                    tB^2-rA^2=eD_0 z^2,\qquad
                    B=\widetilde X A\bmod D_0
\]
has the required local lines at \(r,t\) because \(s\) is a square at both. A primitive integral point on this prescribed sheet has \(A,B\) units at \(D_0\). Indeed at \(p^h\parallel D_0\), divisibility \(p\mid A\) would give \(p\mid B\), and the prescribed line makes the left side divisible by \(p^{h+1}\), forcing \(p\mid z\) and contradicting primitivity.

We detail how to acquire such a point, since finding a rational point of the conic followed by arbitrary primitive normalization need not retain the prescribed line. Use the certificate lattice in coordinates \((B,A,z)\) with the one linear congruence at every one of \(D_0,r,t\) given by the prescribed root and the two known-prime lines \(B=vz\bmod r,\ A=wz\bmod t\). The quotient is cyclic of order \(J=D_0rt\) by CRT and surjectivity. The paired form on the lattice divided by \(J\) is integral, of determinant \(\pm1\). An explicit rational null direction in the lattice is found by the parity sublattice and fixed-dimensional shortest-vector construction for the signed conic, with \(D_0\) in place of \(N\). Its hypotheses \(2\max(r,t)<D_0\), local lines and root hold here. Only a null direction is needed at this stage, so possible native content in that first vector causes no difficulty. [Short representations of a signed input from marked prime ratios](https://github.com/sashakolpakov/wimmelbilder/blob/f0a0741379a3dacb3c23c7cec8c7d683b2bf5c73/research/2026-12-11-234423-044140Z-hourly-c323c68cdc6e/short-representations-of-a-signed-input-from-marked-prime-ratios.md).

Make the null vector primitive in lattice coordinates. Since the lattice form is unimodular, choose an integral vector pairing to one, and subtract a multiple of the null vector to reduce its value to \(s_0\in\{0,1\}\). These two vectors span a unimodular plane; split its orthogonal complement over the integers. A basis of that complement has value \(\eta=\pm1\) by the determinant. Thus in this new integral lattice basis the form reads \(2xy+s_0y^2+\eta z^2\). All steps use fixed-dimensional integral lattice arithmetic of polynomial bit size. For integer \(u\) use the null vector
\[
                          (-s_0-\eta u^2,\ 2,\ 2u).
\]
Divide by its lattice-coordinate content of one or two. The map from the lattice basis to ambient coordinates has determinant \(\pm J\) and Smith factors \(1,1,J\). Away from \(J\), the resulting point is automatically primitive. At each odd prime \(p\mid J\), the map's kernel modulo \(p\) is a single line. As \(u\bmod p\) varies, the displayed vectors have distinct projective directions (the last coordinate divided by the middle is \(u\)). Thus at most one residue \(u\bmod p\) fails ambient primitivity. Draw \(u\) uniformly modulo \(J\) and test the ambient gcd. Independent CRT residues give success at least \(\varphi(J)/J\ge1/(1+\log_2 J)\) and polynomial expected bit cost. Division of the lattice coordinates was performed before the ambient map, preserving all three certificate congruences. This argument for sampling a primitive point on the specified sheet was developed in the collaborating working note *Uniform points of bounded ordinary height on a prescribed conic sheet at odd prime powers*; here no height-shell count or factorization of \(D_0\) is required.

Set
\[
                a=r A,\qquad b=t B,\qquad L=Nz .
\]
Then \(ta^2-rb^2=-eN srt z^2\) and \(a/b=X\bmod N\). In split coordinates the two columns \(e_i\) and \((a,b,0,0,L)\), in head/ternary order, span a rational totally isotropic plane. Their reductions at every native precision form a direct summand, since \(b\) is a native unit. The ternary image modulo \(N\) is a primitive line, and its kernel has precisely the chosen binary direction \(X\).

Apply a rational isometry obtained from a uniform draw at level \(N^{k+1}\) in the \((1,1)\) component. The earlier integral-orbit classification proves transitivity on the full-tail planes with root \(X\) and zero lifting defect modulo \(N^k\). These are exactly the planes admitting an isotropic integral lift at the next digit. A uniform draw in the image group sends the reference plane uniformly over that orbit. In particular the output now consists of **rational columns defining an exactly isotropic plane**, with precisely this uniform finite law at the desired precision. Clearing their denominators away from \(N\) preserves the native submodule. The fraction of all full-tail planes at the given root admitting such a lift is \(1/N\); the procedure generates the liftable part directly. The polynomial bit bounds price the rational output as well as the sampling.


## Lifting one specified plane by a secant

There is a shorter deterministic last step when the target itself is a specified full-tail finite plane with zero defect, rather than an isometry. Read its root \(X\) from the tail-kernel line. Choose a smooth first column and normalize it to \(e_i\) by the coordinate changes in the finite-plane proof. The changes on \(i,j,l\) and on the heads there are exact isometries when their parameters are lifted to rational numbers integral at \(N\). For a scaling by a native unit, use an integer representative and its rational inverse. Their reductions send the observed finite first column to \(e_i\), which suffices.

Clear the first-column multiple in the second column and divide it by its unit second head coordinate. It is now \((a,1,0,0,Nd)\), where \(d\) is specified modulo \(N^{k-1}\). In this chart a zero defect says precisely
\[
                     ta^2-r+e\lambda N d^2=0\bmod N^k,
                     \qquad \lambda=srt .
\]
Indeed the defect divides the original vector's quadratic value by \(N^k\) and reduces modulo \(N\); changes of its lift affect that value by multiples of \(N^{k+1}\). Any lift of \(d\) modulo \(N^k\) can be used.

The opposite rational head of the seed gives a rational point of this affine conic at \(a_0=-rA/(tB),\ d_0=z/(tB)\). Its first coordinate reduces to \(-X\), whereas \(a=X\bmod N\). Hence \(a-a_0\) is a unit at \(N\). Choose an integer
\[
                    u=(d-d_0)/(a-a_0)\pmod {N^k}.
\]
Intersect the rational line \(d'=d_0+u(a'-a_0)\) with the conic. The other intersection is given by
\[
 \Delta=-2(ta_0+e\lambda N d_0u)/(t+e\lambda N u^2),\qquad
 a'=a_0+\Delta,\quad d'=d_0+u\Delta .
\]
The denominator is a native unit, hence nonzero. Substitution and the target congruence show that \(a-a_0\) solves the same linear second-root equation modulo \(N^k\), since the first factor \(a-a_0\) is invertible there. Consequently \(a'=a,\ d'=d\bmod N^k\). Undo the rational chart changes on \(e_i,(a',1,0,0,Nd')\). The result is an exact rational isotropic plane with the specified finite reduction, in polynomial bit work including acquisition of the seed. A supplied target plane furnishes its own root for this procedure. A nonzero defect excludes any such lift, even locally at some native prime. This construction specifies the submodule on reduction; arbitrary prescribed ordered bases of the saturated global integer lattice have additional determinant constraints.

This realizes genuine rational isometries and planes in the prescribed native component. It still uses \(X\) for the seed, and the output retains \(X\). Obtaining a new native square-root direction for the same numerical ratio at total \(L_N[1/4,O(1)]\) cost remains open.
