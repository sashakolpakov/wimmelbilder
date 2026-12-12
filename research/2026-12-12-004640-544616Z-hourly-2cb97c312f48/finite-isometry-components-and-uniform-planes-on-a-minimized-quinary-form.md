# Finite isometry groups and uniform planes on a minimized quinary form

12 December 2026. One can sample the complete finite isometry group of a minimized five-variable form uniformly within specified determinant components, without factoring the odd modulus or knowing a root of the split binary form. The construction uses arbitrary rectangular matrices, a finite matrix square root, and uniform elements of two small classical groups. With a single supplied root one can also sample exactly the uniform law on the isotropic planes having that root as their binary direction. For squarefree inputs these families partition all the planes. We describe what information remains coupled to the supplied root and which new random choice would factor the input.

## The finite group

Let \(N>1\) be odd, \(k\ge2\), \(R=\mathbb Z/N^k\mathbb Z\), \(R_0=\mathbb Z/N^{k-1}\mathbb Z\), and \(S_0=\mathbb Z/N\mathbb Z\). Write \(H=\operatorname{diag}(t,-r)\) for unit coefficients with \(r/t\) a square modulo \(N\). Let \(D\) be the Gram matrix of a ternary form with a supplied change of coordinates invertible at \(N\) to \(e(2ij+\lambda l^2)\), where \(e,\lambda\) are units. Put
\[
 \mathcal Q=\operatorname{diag}(NH,D),\qquad
 \mathcal G=\{g\in\mathrm{GL}_5(R):g^t\mathcal Qg=\mathcal Q\}.
\]
These are isometries of the displayed finite module. The last digit in a binary block is significant, including for isometries which do not lift to isometries over the \(p\)-adic integers. The data and the method of constructing such a ternary basis independently of a protected native square root are described in the earlier note. [Primitive quinary zeros before and after minimization at the input](https://github.com/sashakolpakov/wimmelbilder/blob/a1222224a27027f1347350edf2958bb3d6afbee2/research/2026-12-12-002511-025600Z-hourly-7f689589768f/primitive-quinary-sampling-before-and-after-native-minimization.md).

Write \(g=\left(\begin{smallmatrix}U&V\\ W&S\end{smallmatrix}\right)\) in binary and ternary blocks. The last Gram equation makes \(S^tDS=D\bmod N\), so \(S\) is invertible in \(R\). Use the arbitrary \(2\times3\) graph parameter \(C=VS^{-1}\), and form
\[
 P=I_2+NC D^{-1}C^tH,\qquad T=I_3+ND^{-1}C^tHC.
\]
Both \(P-I\) and \(T-I\) are nilpotent of order at most \(k\). For either matrix \(I+Z\), set
\[
             (I+Z)^{-1/2}=\sum_{j=0}^{k-1}
                      (-1)^j {2j\choose j}\,4^{-j} Z^j .
\]
The formal binomial identity proves this is an inverse square root in the finite ring, including when a prime factor of \(N\) is at most \(k\). The matrices \(P,T\) are self-adjoint for \(H,D\) respectively, as are their inverse square roots.

The complete parametrization is
\[
 \begin{split}
 S&=T^{-1/2}O_3,\qquad V=CS,\qquad W=-ND^{-1}C^tHU,\\
 U&=P^{-1/2}O_2\pmod {N^{k-1}},
 \end{split}
\]
where \(O_3^t D O_3=D\) over \(R\) and \(O_2^t H O_2=H\) over \(R_0\). All four remaining digits of \(U\) are free modulo \(N\). To check the parametrization, the ternary-column equation is \(S^tDT S=D\). The off-diagonal equation determines \(W\) as written because \(S\) and \(D\) are invertible. The binary equation left over is \(NU^t H P U=NH\) in \(R\), which gives precisely the equation modulo \(N^{k-1}\). Conversely every resulting matrix is invertible by its triangular reduction modulo \(N\). Recovering \(C,O_3,O_2\) and the four digits from the matrix shows that the parametrization counts each isometry exactly once, after fixing canonical digit representatives.

The pair of signs referred to here is
\[
              \delta_2=\det U\bmod N,\qquad \delta_3=\det S\bmod N .
\]
Each is an element of \(\mu_2(S_0)=\{u:u^2=1\bmod N\}\), allowing different signs at different native primes. Since \(W=0\bmod N\), both are homomorphisms. A specified sign lifts uniquely to a square root of unity at every higher precision by ordinary Newton lifting. Each pair is attainable already with block matrices: a binary reflection multiplied coordinatewise as \(\operatorname{diag}(\delta_2,1)\) and the ternary scalar \(\delta_3 I_3\) suffice. We write \(\mathcal G_0\) for the kernel of both signs.

## Exact sampling in every specified component

Choose \(C\) uniformly in \(R^{2\times3}\) and choose the four top digits uniformly. The remaining independent factors have exact samplers that work on unfactored \(N\).

For \(O_2\) work in \(A=R_0[\alpha]/(\alpha^2-r/t)\), with conjugation \(\bar\alpha=-\alpha\). Multiplication by \(x+y\alpha\) scales the binary norm by \(x^2-(r/t)y^2\). Every binary isometry of determinant one is multiplication by a norm-one element. Its first column gives this element, and after dividing it out an isometry fixing the first coordinate vector must fix the second by orthogonality and determinant. Draw \(z\) uniformly from \(A^\times\) by a determinant gcd test and output multiplication by \(z/\bar z\). This homomorphism is onto the norm-one group with constant fibers. Indeed at each prime power the algebra is a product of two copies of the base ring, conjugation exchanges them, and the homomorphism is \((u,v)\mapsto (u/v,v/u)\). The promise on \(r/t\) establishes this description without giving the algorithm a root. The unit density is \(\prod_{p\mid N}(1-1/p)^2\). Finally multiply by \(\operatorname{diag}(\widetilde\delta_2,1)\) for the chosen sign over \(R_0\).

For \(O_3\) use traceless matrices in the given split coordinates. The map
\[
 (i,j,l)\longmapsto \begin{pmatrix}l&i\\2j/\lambda&-l\end{pmatrix}
\]
identifies the ternary value with \(-e\lambda\) times the determinant. Conjugate by a uniform \(2\times2\) invertible matrix over \(R\). Its action has determinant one, since conjugation on all matrices has determinant one and the trace decomposition splits off a fixed scalar line. The kernel consists exactly of the scalar units. For clarity, surjectivity onto the special orthogonal group holds even at nonreduced prime powers. Over \(\mathbb F_p\) the special orthogonal group permutes the \(p+1\) conic lines. A stabilizer has at most \(p(p-1)\) elements: the image of the first null basis vector is a nonzero multiple of itself, the image of the orthogonal anisotropic basis vector is determined up to adding a multiple of the first once determinant one fixes its sign, and the last vector follows from its pairings and value. Thus the group has size at most \(p(p^2-1)\), which the projective general linear image already attains. Each subsequent prime-power digit has at most \(p^3\) lifts per isometry because the space of skew-adjoint three-by-three matrices has dimension \(\binom32=3\) modulo \(p\). The image of \(\mathrm{GL}_2\) modulo scalars increases by exactly \(p^3\) per digit, so equality persists. CRT proves the assertion over \(R\). The determinant acceptance probability of a random matrix is \(\prod_{p\mid N}(1-p^{-1})(1-p^{-2})\). Multiply the resulting ternary isometry by \(\widetilde\delta_3 I_3\) to sample its prescribed component.

The products in these acceptance probabilities have inverse polynomial growth in \(\log N\): use \(\prod_{p\mid N}(1-p^{-1})^{-1}\le1+\log_2 N\) and \(\prod_p(1-p^{-2})>0\). The preceding bijection therefore gives an **exact uniform sample in any supplied component**, in expected bit work polynomial in \(k,\log N\) and the coefficient lengths. The cardinality of one component is
\[
 (N^k)^6\,N^4\,\varphi(N^{k-1})\,(N^k)^3\prod_{p\mid N}(1-p^{-2}).
\]
This expression is a count, and evaluating it is unnecessary for the algorithm.

One can also prescribe exact total determinant one whenever \(\delta_2\delta_3=1\bmod N\). The Schur determinant identity gives \(\det g=\det P\,\det U\,\det S\). Also \(\det P=\det T\) by the rectangular determinant identity. The determinants of their inverse square roots coincide, being square roots of the same unit with reduction one modulo \(N\). It follows that \(d=\det g\) is one modulo \(N^{k-1}\) in this component. Left-multiply by \(\operatorname{diag}(d^{-1},1,I_3)\). The correcting matrix is an isometry because \(N(d^{-2}-1)=0\) in \(R\). Each determinant-one output has exactly \(N\) preimages under this correction, the orbit obtained by scaling the first head row by an element of \(1+N^{k-1}R\). This proves exact uniformity at the extra determinant constraint.

In contrast, a draw uniform over **all** the determinant-one isometries would factor every odd \(N\) with at least two distinct primes with probability \(1-2^{1-\omega(N)}\). Indeed the map to \(\delta_2\) is still surjective: use \(\operatorname{diag}(\widetilde\delta,1,\widetilde\delta I_3)\). Thus \(\delta_2\) is uniform among all CRT signs and \(\gcd(\delta_2-1,N)\) splits unless the signs agree everywhere.

For an arbitrary integral finite isometry, even one chosen in response to samples, its action on a binary head line has a simple test. In the radical of the reduction modulo \(N\), it acts by \(U\), satisfying \(U^t H U=H\bmod N\). Set \(J=\left(\begin{smallmatrix}0&r/t\\1&0\end{smallmatrix}\right)\). Then \(J\) is \(rH^{-1}\) times the alternating matrix with upper-right entry one, so \(U^{-1}J U=(\det U)J\bmod N\). The graph line \((X,1)\) has eigenvalue \(X\), hence its transformed eigenvalue and slope are \(\delta_2 X\). If this differs from \(X\) by mixed native signs, the written matrix already exposes the factor through \(\delta_2\).

## Uniform planes with a prescribed root

In this section write \(S=\mathbb Z/N\mathbb Z\) and \(M=|R|=N^k\). In the public split ternary basis the minimized form is
\[
 Q=N(ta^2-rb^2)+e(2ij+\lambda l^2),
\]
where \(t,r,e,\lambda\) are units at \(N\). A plane means a totally isotropic rank-two direct summand of \(R^5\). Call it **full-tail** if the image of its reduction modulo \(N\) under projection to the three tail coordinates is a rank-one direct summand of \(S^3\). Equivalently that image is generated by one unimodular column. This is a condition at the full powers in \(N\).

Every such plane specifies one root of \(r/t\) modulo \(N\). Indeed the kernel of its tail projection modulo \(N\) is a free line, since over each prime-power component the map onto the image line is a split surjection from a free plane. A generator lifts to a vector in the original plane whose tail is divisible by \(N\). Dividing its equation modulo \(N^2\) by \(N\) gives \(ta^2-rb^2=0\bmod N\). Its head is primitive at every prime, because the plane is a direct summand and the kernel generator is primitive there. The binary equation makes both head entries units, so the kernel head is exactly the line generated by \((X,1)\) for a unique \(X^2=r/t\bmod N\).

If \(N\) is squarefree, every plane is full-tail. At a native prime the ternary image is totally isotropic for a nonsingular ternary form, hence has dimension at most one. If it had dimension zero at \(p\), both basis columns would have tail divisible by \(p\), and their binary heads would span the full binary space modulo \(p\). For every combination its equation modulo \(p^2\), divided by \(p\), would force \((N/p)(ta^2-rb^2)=0\bmod p\). This contradicts nonsingularity of the binary form since \(p\parallel N\). The images are therefore lines at every \(p\), and CRT gives the required direct summand over \(S\).

**Theorem.** Given a root \(X\) modulo \(N\), one can sample exactly uniformly from the full-tail planes with kernel root \(X\), or from all their ordered bases, in expected time polynomial in \(k\), \(\log N\) and the public data length. The numbers of such planes are equal for every root. If \(X\) is uniform among all roots, averaging the output over \(X\) therefore gives the uniform full-tail plane law; for squarefree \(N\) this is the uniform law on all the planes. The sampled plane records the supplied root.

Choose a first zero \(v\) uniformly among those with smooth tail at every native prime. Explicitly, take both heads uniformly modulo \(N^k\); generate a smooth ternary zero modulo \(N\) by the scaled conic parametrization and lift its three coordinates to the required ternary value at each successive base-\(N\) digit. Each smooth lift has \(N^2\) choices with the heads fixed. Modulo \(p\) there are \(p^2-1\) eligible ternary tails, and smooth lifting of the quinary vector gives exactly
\[
                         M^4\prod_{p\mid N}(1-p^{-2})
\]
possible first columns.

Here are explicit invertible coordinate changes sending this particular first column to \((i=1,j=0,a=b=l=0)\). First use the shear
\[
 (i,j,l)\longmapsto
    (i-\lambda s l-\lambda s^2j/2,\ j,\ l+s j).
\]
If \(j\ne0\bmod p\), the first new coordinate modulo \(p\) is \(-\lambda(l+s j)^2/(2j)\), since the original tail is null there. Exactly one \(s\bmod p\) is forbidden. If \(j=0\bmod p\), then \(l=0\bmod p\) and \(i\) is already a unit there. Draw \(s\bmod N\) independently until the new first coordinate is a unit at \(N\). Success probability is at least \(\varphi(N)/N\ge1/(1+\log_2 N)\). Take any lift of the accepted shear parameter to \(R\).

Write \(u=(a,b,l)\) and \(w(u)=N(ta^2-rb^2)/e+\lambda l^2\), with associated symmetric bilinear form \([\ ,\ ]_w\). Fixing \(i\), the translation
\[
 u\longmapsto u+i h,\qquad
 j\longmapsto j-[u,h]_w-iw(h)/2
\]
preserves \(2ij+w(u)\), with inverse obtained by negating \(h\). For the new first column \((i_0,j_0,u_0)\), choose \(h=-u_0/i_0\). Its translated \(u\) and \(j\) both vanish by the equation. Scale \((i,j)\mapsto(i/i_0,i_0j)\). The shear and scaling act invertibly on the tails and preserve the heads. Modulo \(N\) the translation acts on tails by
\[
  (i,j,l)\longmapsto(i, j-\lambda l h_l-i\lambda h_l^2/2,l+i h_l).
\]
This tail map is invertible and independent of the heads, while heads of tail-kernel vectors are unchanged because \(i=0\bmod N\). Thus every change and its inverse preserve the full-tail condition and the actual kernel head line.

In the normalized chart write a second column as \(c v+(A,B,0,J,L)\) in \((a,b,i,j,l)\) coordinates. Orthogonality forces \(J=0\). Full tail requires \(L=0\bmod N\). Lift the supplied root to \(\xi^2=r/t\bmod N^k\), put \(U=A-\xi B,\ V=A+\xi B\), and prescribe \(V\) to be a unit and \(U=0\bmod N\). These are exactly primitivity of the residual head and its prescribed kernel line. Take \(c\in R\), \(V\in R^\times\), and \(L\in NR\) independently uniformly. The remaining equation fixes
\[
             U=-\frac{e\lambda}{tV}\frac{L^2}{N}
                       \pmod {N^{k-1}} .
\]
Take any of the \(N\) lifts uniformly. Because \(N\mid L\) and \(k\ge2\), every such \(U\) has the required reduction modulo \(N\). Undo the two binary coordinates and all the isometries. For each smooth first column and each chosen shear this gives exactly \(M\varphi(M)(M/N)N=M^2\varphi(M)\) equally likely second columns. Hence the initial pair is uniform among ordered bases with a smooth first column in the specified family.

In any full-tail plane, primitive first columns are uniform over the nonzero vectors in its reduction modulo each \(p\), with constant lift multiplicity. A first column is smooth at \(p\) precisely when its reduction misses the kernel line. Its fraction among primitive first columns is \((p^2-p)/(p^2-1)=p/(p+1)\). The fraction of all ordered bases having a smooth first column is consequently \(\prod_{p\mid N}p/(p+1)\), independent of the plane. Forgetting the basis gives a uniform plane. Multiplication of its two columns by an independent uniform \(G\in\mathrm{GL}_2(R)\) gives a uniform unrestricted ordered basis; draw matrices until the determinant is a unit. The acceptance probability \(\prod_{p\mid N}(1-p^{-1})(1-p^{-2})\) has polynomial reciprocal. Since \(|\mathrm{GL}_2(R)|=M^4\prod_{p\mid N}(1-p^{-1})(1-p^{-2})\), the exact number of planes for each prescribed root is
\[
 \frac{M^4\prod_{p\mid N}(1-p^{-2})\ M^2\varphi(M)}
      {|\mathrm{GL}_2(R)|\prod_{p\mid N}p/(p+1)}
     =M^3\prod_{p\mid N}(1+1/p).
\]
None of these count products needs to be evaluated by the sampler.

The kernel root can also be read from an arbitrary returned basis. Replace its first column by first plus \(s\) times second, taking uniform \(s\bmod N\) until the tail coordinates jointly generate the unit ideal. At most one residue per prime is forbidden. Use the ternary shear to find a unit tail pivot, then clear that entry in the other column modulo \(N\). The full-tail property now makes its entire tail zero modulo \(N\). Its binary ratio is exactly \(X\). Thus a uniform supplied mark achieves the uniform plane marginal, and comparing this extracted ratio against that same mark gives equal roots at every native power.

## Finite isometry transitivity and the integral lifting invariant

Work with \(Q=NB+eF\), \(R=\mathbb Z/N^k\mathbb Z\) and \(S=\mathbb Z/N\mathbb Z\), \(k\ge2\). The kernel of the local determinant signs of the binary and ternary blocks in the finite isometry group acts transitively on the full-tail planes with a given kernel root \(X\). To see that it preserves this set, write an isometry in head/tail blocks \(\left(\begin{smallmatrix}A&B_1\\C&D\end{smallmatrix}\right)\). Modulo \(N\) it preserves the radical of \(Q\), so \(C=0\bmod N\) and \(D\) acts invertibly on tails. Reducing its head identity modulo \(N^2\) and dividing by \(N\) gives \(A^{\mathsf T}H A=H\bmod N\), with \(H\) the Gram matrix of the binary form. In the split binary chart the two isotropic residue lines at a prime are preserved by determinant \(+1\) and interchanged by determinant \(-1\). Each residue slope has a unique lift to an isotropic line at the corresponding prime power. Thus a positive binary determinant at every prime preserves the kernel root even at repeated powers.

Choose a first column of the plane with smooth tail everywhere, and send it to \(e_i\) by the split-chart coordinate changes. They have positive binary and ternary block signs. The residual second column has \(J=0\), \(V\) unit and \(L\in NR\), with equation \(NtUV+e\lambda L^2=0\). Subtract its multiple of the first column to clear \(i\). Fix \(i,j\) and apply the invertible residual isometry
\[
 L\longmapsto L+NsV,\qquad
 U\longmapsto U-(e\lambda/t)(2sL+Ns^2V),\qquad V\longmapsto V .
\]
Choose \(sV=-L/N\bmod N^{k-1}\) to clear \(L\). The residual equation now gives \(U=0\bmod N^{k-1}\). Set \(q=U/V\) and apply \(U\mapsto U-qV\), fixing the other coordinates. It changes the value by \(-NtqV^2=0\bmod N^k\) and kills \(U\). Both residual changes have unipotent head and tail blocks modulo \(N\). Scaling the second basis vector sets \(V=1\), giving the same canonical plane for every input plane with this root. This proves finite transitivity. A uniformly drawn finite group element sends the canonical plane to a uniform plane in the fiber by orbit-stabilizer.

There is a finer statement if the isometries must lift to exact isometries over \(\prod_{p\mid N}\mathbb Z_p\). Define a defect in \(S\) up to a unit square. Take a plane vector \(w\) whose reduction modulo \(N\) generates the tail-kernel line, lift its entries arbitrarily and set
\[
                            d(w)=Q(w)/N^k\pmod N .
\]
The entire gradient at \(w\) is divisible by \(N\), so changing any coordinate by a multiple of \(N^k\) changes the value by a multiple of \(N^{k+1}\). With a smooth first column \(v\), another such generator is \(u w+N b v\) modulo \(N^k\), \(u\) a unit. All values and pairings on the plane vanish modulo \(N^k\), giving \(d(uw+Nbv)=u^2d(w)\) in \(S\). The unit-square orbit of \(d\) is intrinsic, and exact native isometries preserve it.

To classify the orbits, lift the smooth first column to an exact native zero using its unit tail derivative at each prime, and lift \(\xi\) to an exact root in the product of native rings. The displayed normalization of the first column and the \(L\)-shear are reductions of exact native isometries. Clearing the first-coordinate multiple and normalizing \(V=1\) thus reduce each plane to
\[
       P_\delta=\langle e_i,\ (U=N^{k-1}\delta,V=1,i=j=L=0)\rangle,
             \qquad \delta\in S .
\]
Its defect as written is \(t\delta\). The exact split-binary isometries \((U,V)\mapsto(sU,s^{-1}V)\), \(s\) a native unit, transform \(P_\delta\) into \(P_{s^2\delta}\) after rescaling the second basis vector. Thus the defect orbit is also sufficient. At \(p^h\parallel N\), there are \(1+2h\) unit-square orbits, one zero and two unit squareclasses at each valuation less than \(h\). These classify the orbits of the positive-block-sign native isometries for fixed \(X\).

A plane lifts to level \(N^{k+1}\) if and only if its defect vanishes. Necessity follows by lifting its kernel vector in the lifted plane and using lift independence. Sufficiency follows from the native normal form with \(\delta=0\), which has an exact isotropic plane lift. For a uniform full-tail plane at fixed \(X\), the normalized \(\delta\) is uniform in \(S\) when its smooth first column and residual generator are sampled as above: the last \(N\)-valued digit of \(U\) is free, and the \(L\)-shear and division by \(V\) transform this digit by an affine bijection. The probability of the integral orbit indexed by a unit-square class \(C\subset S\) is \(|C|/N\). In particular precisely \(1/N\) of the full-tail planes lift to level \(N^{k+1}\) or to all native precisions. The final finite shear \(U\mapsto U-qV\) changes a nonzero defect to zero. It then has no integral native isometry lift. These are statements about the product of local integral isometry groups; a single rational isometry satisfying prescribed global conditions is a separate arithmetic problem.

**Sampling a supplied integral orbit.** Given a representative \(d_0\in S\) of the desired intrinsic defect, draw a uniformly random \(s\in S^\times\) and set \(\delta=t^{-1}d_0s^2\bmod N\). This is uniform on the desired normalized orbit, since all fibers of the group action on that orbit have the same size. Use the smooth first-column sampler and its normalization to \(e_i\). Draw \(c\in R\), \(V\in R^\times\) and \(L\in NR\) as before, independently. In place of the free last digit of \(U\), set
\[
                   U=V N^{k-1}\delta
                       -\frac{e\lambda}{t V}\frac{L^2}{N}\pmod {N^k}.
\]
For \(L\in NR\), the quotient \(L^2/N\) is well defined modulo \(N^k\): changing \(L\) by \(N^k a\) changes this quotient by \(2N^{k-1}La+N^{2k-1}a^2\). The assigned \(U\) satisfies the residual equation, and the exact \(L\)-shear followed by division of the second column by \(V\) gives the required \(P_\delta\) modulo \(N^k\). Computing the binary coordinates with \(\xi^2=r/t\bmod N^k\) suffices, since any root error at that precision acquires a factor of \(N\) in \(Q\). For fixed first column, \(c,V,L\), this choice replaces the free \(N\)-valued digit by precisely its uniform conditional law on the requested square orbit. Reversing the coordinate changes and forgetting the basis gives an exact uniform plane in this prescribed integral orbit. The smooth-first multiplicity is constant per plane. A subsequent uniform basis change gives a uniform ordered basis if requested. All operations use expected polynomial bit work and require neither the factorization of \(N\) nor a native integral matrix draw.

## Checks and the acquisition question

For \(N=3,k=2,t=r=e=\lambda=1\), direct enumeration gives 972 planes at each of the two roots, in agreement with \(9^3(1+1/3)\). One enumeration procedure chooses reduced row-echelon bases of two-dimensional subspaces modulo three, then enumerates the \(3^6\) graph lifts of each to modulus nine, testing the two quadratic values and the cross pairing. Each plane is counted once. At each root, 324 planes occur at each of the three defect values normalized to \(V=1\) in the canonical chart. Separately, exact modular matrix calculations checked the block parametrization, determinant correction and transported slope in 120 choices using \(N=3,5,15,45,135\) and \(k=2,3,4\), including nonconstant CRT signs. These checks supplement the proofs.

On a squarefree input let \(f=2^{\omega(N)}\). Draw a uniform root \(X\), and then two independent planes conditional on that same \(X\). The two marginals are uniform on all planes. Their joint law is precisely the independent product law conditioned on equality of the two extracted roots, an event of probability \(1/f\) under the product. Thus its total variation distance from the product is \(1-1/f\). If independent fair global signs are also permitted on each root, that distance becomes \(1-2/f\). This comparison, pointed out by the marked-neighbor collaborator, makes the missing independence explicit: a source within total variation \(\epsilon\) of the true product law gives a factor with probability at least \(1-2/f-\epsilon\).

The supplied-component group sampler, the fixed-root plane sampler and the integral-orbit sampler all use expected polynomial bit work. A sampler of two genuinely independent planes on the same squarefree instance, or a source of mixed determinant signs in the full group, would suffice for a factoring comparison. Neither operation follows by repeated use of the same protected root. All-input classical factoring within \(L_N[1/4,O(1)]\) remains open here.
