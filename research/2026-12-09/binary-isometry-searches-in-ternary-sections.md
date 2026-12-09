# Searching binary sections for isometries with mixed discriminant signs

Let \(G_+,G_-\) be oriented positive integral binary Gram matrices of the same determinant \(M\), each with cyclic discriminant group. Given \(H\ge1\), all rational maps \(S\) from the first lattice space to the second with \(S^tG_-S=G_+\) and reduced matrix denominator at most \(H\) can be listed directly in
\[
        O\!\left((1+H^2/\sqrt M)\operatorname{poly}(\log(2M),\log(2H))\right)
\]
bit operations in reduced bases. The denominator is the least positive \(d\) with \(dS\) integral in the given lattice bases. The bound includes both orientations and an empty output. For arbitrary input bases first charge polynomial work in their written lengths for Gauss reduction, tracking their orientations. Converting individual answers back incurs the corresponding bit cost. The application below extracts a binary search from a specified discriminant class in variable rank. Another construction uses any two supplied primitive normals of equal length. [Quaternion source](semiprime-recovery-2026-12-01/forced-three-neighbors-and-quaternion-cross-isometries.md) · [High-rank pair and discriminant class](semiprime-recovery-2026-12-01/high-rank-short-pairs-and-cyclic-discriminant-readout.md)

## The two integral matrix lattices

Let \(\Omega=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\) and \(J_\pm=\Omega G_\pm\), in positively oriented bases. For each \(\epsilon=\pm1\) compute an integral basis of
\[
        \Lambda_\epsilon=\{A\in M_2(\mathbb Z): A J_+=\epsilon J_- A\}
\]
as the saturated integer kernel of the four linear entry equations, using Smith or Hermite normal form. On this lattice set \(Q_\epsilon(A)=\epsilon\det A\).

To identify the two spaces, choose real matrices \(C_\pm\) of positive determinant with \(C_\pm^t C_\pm=G_\pm\). Both have determinant \(\sqrt M\), and \(C_\pm J_\pm C_\pm^{-1}=\sqrt M\,\Omega\) by \(C\Omega C^t=(\det C)\Omega\). In the auxiliary orthonormal coordinates, \(\widetilde A=C_- A C_+^{-1}\) therefore acts on \(\mathbb C\) as \(z\mapsto\alpha z\) in the positive branch or \(z\mapsto\alpha\bar z\) in the negative branch. In either case \(\det\widetilde A=\det A\), so \(Q_\epsilon(A)=|\alpha|^2\). Each real solution space has dimension two. Since the equations have integer coefficients, each integer kernel has rank two. Every nonzero member has \(A^tG_-A=Q_\epsilon(A)G_+\). Conversely, every rational cross-isometry satisfies the equations for its orientation by the same coordinate change.

## Area bound in either orientation

Take two independent matrices \(A,B\in\Lambda_\epsilon\), with complex coefficients \(\alpha,\beta\) in the preceding identification. Their Euclidean parallelogram in the \(Q_\epsilon\) metric has area \(|\operatorname{Im}(\bar\alpha\beta)|\). The integer matrix \(P=\operatorname{adj}(A)B=(\det A)A^{-1}B\) commutes with \(J_+\). Over the rationals this gives \(P=xI+yJ_+\). Indeed, in the orthonormal source coordinates \(P\) is complex-linear, and in the original coordinates \(x=\operatorname{tr}(P)/2,\ y=P_{21}/a\) for \(G_+=\left(\begin{smallmatrix}a&c\\c&e\end{smallmatrix}\right)\).

In the positive branch \(C_+PC_+^{-1}\) multiplies by \(|\alpha|^2\beta/\alpha=\bar\alpha\beta\). In the negative branch \(A^{-1}B\) in orthonormal coordinates multiplies by \(\overline{\beta/\alpha}\), and \(\det A=-|\alpha|^2\). Consequently \(P\) multiplies by \(-\overline{\bar\alpha\beta}\). Both coefficients have imaginary part \(\operatorname{Im}(\bar\alpha\beta)\). Since \(J_+\) multiplies by \(i\sqrt M\), the area is \(\sqrt M\,|y|\).

Integrality of the off-diagonals and diagonal difference of \(P\) gives \(ay,ey,2cy\in\mathbb Z\). Cyclicity gives \(\gcd(a,e,c)=1\), so \(\gcd(a,e,2c)\mid2\) and \(2y\in\mathbb Z\). Independence makes the area positive. Every basis of \(\Lambda_\epsilon\) therefore has covolume \(\Delta_\epsilon\ge\sqrt M/2\) in the \(Q_\epsilon\) metric.

## Enumeration and readout

Compute the binary quadratic form \(Q_\epsilon\) on the integer kernel basis using determinants and polarization, and Gauss-reduce it by exact rational arithmetic. For a primitive matrix \(A\) in the kernel, \(Q_\epsilon(A)\) is a positive integer. If it is a square \(d^2\le H^2\), emit \(\pm A/d\) once per primitive line. These are all the qualifying lines. Indeed the rational normalization requires a rational square root. Primitivity in the kernel is exactly coprimality of the four matrix entries because the kernel is saturated. Hence the displayed \(d\) is the reduced matrix denominator. Clearing denominators projectively in any desired isometry gives one of the inspected primitive matrices.

For a shortest reduced basis vector of length \(\lambda\), inspect its primitive line once if \(\lambda\le H\). The radius-\(H\) disk meets at most \(2\lfloor H\lambda/\Delta_\epsilon\rfloor\) parallel lattice lines outside this line, each with at most \(1+2H/\lambda\) candidates. If \(\lambda>H\) the disk has no nonzero candidates. This proves the bound using \(\Delta_\epsilon\ge\sqrt M/2\). The actual computation uses only integer kernels, determinants, rational quadratic inequalities and square tests. The reduced input Gram entries are \(O(M)\), the kernel has fixed ambient dimension, and its computed basis and metric have polynomial bit lengths in \(\log(2M)\). Exact Gauss reduction and enumeration within radius \(H\) have polynomial per-candidate bit cost in the stated parameters.

## An intrinsic binary plane carrying an order-\(N\) tag

Let \(K\) be a positive definite integral lattice with a written Gram basis, let \(N>1\) be odd, and suppose \(h_0\in K\) satisfies
\[
 h_0\cdot K\subseteq N\mathbb Z,\qquad h_0^2=Na,\qquad (a,N)=1.
\]
Use \(\mathcal R=\mathbb Z_{(N)}=\{u/v:(v,N)=1\}\). The class of \(h_0/N\) in \(K^*/K\) has order \(N\). Indeed, \(mh_0/N\in K\) implies \(N\mid h_0\cdot(mh_0/N)=ma\).

Suppose the Gram matrix of \(K\) has positive rank modulo every prime dividing \(N\). This holds when \(K\) has rank at least two and cyclic discriminant group, by Smith normal form. Test the norms of basis vectors and pairwise basis-vector sums against \(N\). A proper gcd is a factor. Otherwise a tested norm is a unit, since vanishing of all the norms modulo any odd prime forces all Gram entries to vanish there. Select such a vector \(w\), put \(c=w^2\), \(b=h_0\cdot w/N\), and set \(B_0=\mathbb Zh_0+\mathbb Zw\). Its Gram determinant is \(D_0=N\delta\), where \(\delta=ac-Nb^2\) is a unit modulo \(N\). In particular the two vectors are independent. For \(x\in K\) write \((x\cdot h_0,x\cdot w)=(Nz,t)\). The coordinates of its orthogonal projection to \(B_{0,\mathbb Q}\) in the displayed basis are
\[
              \frac{1}{\delta}(cz-bt,\ at-Nbz).
\]
Consequently the projection sends \(K_{\mathcal R}\) onto \(B_{0,\mathcal R}\). Set \(B=K\cap B_{0,\mathbb Q}\) by integral saturation. The index \([B:B_0]\) is coprime to \(N\), and
\[
 K_{\mathcal R}=B_{\mathcal R}\perp(K\cap B^\perp)_{\mathcal R}.
\]
Thus every rational isometry \(S\) of \(B\) whose matrix denominator is coprime to \(N\) extends by the identity on the complementary rational space to an isometry of \(K_{\mathcal R}\). Its inverse is integral there too, since the binary determinant is \(\pm1\). In the local basis \((h_0,w)\) the Gram matrix modulo \(N\) is \(\operatorname{diag}(0,c)\), so its radical is the free line on \(h_0\). Write \(Sh_0=\rho h_0+Nz\), with \(z\in B_{\mathcal R}\) and \(\rho\) a unit modulo \(N\). Comparing norms modulo \(N^2\) gives \(a\rho^2=a\) modulo \(N\), since \(h_0\cdot z\in N\mathcal R\). Hence \(\rho^2=1\) modulo \(N\). This proves the sign assertion at every odd prime power dividing \(N\). One reads \(\rho\) from the first local coordinate of \(Sh_0\). A proper \(\gcd(\rho-1,N)\) gives the factor when the signs differ.

Here is the binary inventory bound, including the effect of content. In any basis of \(B\), let \(G\) be its Gram matrix, \(D=\det G=D_0/[B:B_0]^2\), and \(k\) the gcd of its entries. Since \(w^2=c\) is an \(N\)-unit, \((k,N)=1\). Thus \(D/k^2\) is a positive integer multiple of \(N\). The preceding matrix-lattice area bound now uses \(\gcd(G_{11},G_{22},2G_{12})\mid2k\). It gives covolume at least \(\sqrt D/(2k)\ge\sqrt N/2\) for each orientation. The complete binary-denominator search through \(H\) therefore takes \(O((1+H^2/\sqrt N)\operatorname{poly}(s,\log(2H)))\) bit operations, where \(s\) is the written input size.

Using the saturated \(B\) also permits a full-lattice denominator test. A rational isometry of \(K_{\mathbb Q}\) fixing \(B^\perp\cap K_{\mathbb Q}\) pointwise preserves \(B_{\mathbb Q}\). If its denominator in \(K\) divides \(d\), its restricted denominator in \(B\) divides \(d\) by saturation. Enumerate the cores through \(H\), form the extensions, and retain exactly those with full denominator through \(H\). Apply the local sign test to the outputs whose denominators are coprime to \(N\).

## A shared binary plane for the short-pair source

Use the notation and preprocessing of [High-rank short pairs and complete cyclic-discriminant tests](semiprime-recovery-2026-12-01/high-rank-short-pairs-and-cyclic-discriminant-readout.md). The primitive vector \(\alpha\in\mathbb Z^{r+1}\) has norm \(N\). The first two vectors \(u,w\) of the LLL basis of \(\alpha^\perp\cap\mathbb Z^{r+1}\) span the two auxiliary directions, and \(\beta_\pm\) belong to their rational span. The full lattices are \(K_\pm=(\alpha,\beta_\pm)^\perp\cap\mathbb Z^{r+1}\). Their native order-\(N\) tags are represented by \(\kappa_\pm=z_\pm-\alpha/N\), with integral \(z_\pm\) satisfying \(z_\pm\cdot\alpha=1\) and \(z_\pm\cdot\beta_\pm=0\). The supplied rational orthogonal reference
\[
                T_0=-I+2uu^{\mathsf T}/u^2
\]
sends \(K_{+,\mathbb Q}\) to \(K_{-,\mathbb Q}\), is integral at the primes of \(N\), and acts on the native tags by the common sign \(-1\).

Let \(V=\operatorname{span}_{\mathbb Q}(u,w)\) and \(\Delta=\det\operatorname{Gram}(u,w)\). If \(s_i\) are the squared Gram--Schmidt lengths, \(\Delta=s_1s_2\), \(s_2\ge\sqrt{\Delta/2}\), and \(s_i\ge2^{2-i}s_2\) for \(i\ge3\). Their product is \(N\), giving
\[
     N\ge\Delta^{r/2}2^{-r(r-2)/2},\qquad
     0<\Delta\le 2^{r-2}N^{2/r}<N.
\]
The strict inequality uses \(2<r\le\lfloor\log_2N\rfloor<\log_2N\) for odd \(N\). Thus \(\gcd(\Delta,N)\) either supplies a proper factor or certifies an \(N\)-unit. Continue on the unit branch.

For \(r\ge4\), compute \(C=(\alpha,u,w)^\perp\cap\mathbb Z^{r+1}\). Choose integral \(z\) with \(z\cdot\alpha=1\) by Bézout, and form
\[
 z'=\Delta\operatorname{proj}_{V^\perp}(z),\qquad h_0=Nz'-\Delta\alpha.
\]
The Gram adjugate makes \(z'\) integral. It satisfies \(z'\cdot\alpha=\Delta\), so \(h_0\in C\), \(h_0\cdot K_\pm\subseteq N\mathbb Z\), and \(h_0^2=N(Nz'^2-\Delta^2)\). Moreover \(h_0/N-\Delta\kappa_\pm=z'-\Delta z_\pm\in K_\pm\). This is the same unit multiple of each native tag.

For every \(\ell\mid N\) prime, \(V\) reduces to a nondegenerate plane, so its orthogonal complement modulo \(\ell\) is nondegenerate of dimension \(r-1\). In that space \(\alpha\) is nonzero and isotropic. Its perpendicular has one-dimensional radical and Gram rank \(r-3\). This perpendicular is exactly the reduction of \(C\). Indeed, the integral localized projection onto \(V^\perp\) splits the plane off, and the functional \(x\mapsto x\cdot\alpha\) there is surjective locally because \(z'\cdot\alpha=\Delta\) is a unit. Its kernel therefore commutes with reduction. Apply the preceding basis stencil in \(C\) to get a factor or a vector \(w_1\in C\) of \(N\)-unit norm. The plane \(P=\operatorname{span}_{\mathbb Q}(h_0,w_1)\) lies in both full spaces. Its saturated lattice \(B=P\cap\mathbb Z^{r+1}=P\cap K_+=P\cap K_-\) is identical on both sides, and \(T_0|_P=-I\).

Consider precisely the rational cross-isometries \(F:K_{+,\mathbb Q}\to K_{-,\mathbb Q}\) agreeing with \(T_0\) on \(P^\perp\cap K_{+,\mathbb Q}\). They are uniquely \(F=T_0(S\oplus I)\), with \(S\) an isometry of \(P\). If the full matrix denominator is \(d\), then \(dS(B)=-dF(B)\subseteq B\). Every member of this frame class through full horizon \(H\) is therefore found by the binary inventory through the very same \(H\), followed by exact extension and a full matrix denominator check in the supplied kernel bases. The cost is \(O((1+H^2/\sqrt N)\operatorname{poly}(s,\log(2H)))\). For each locally integral output the order-\(N\) multiplier is \(-\rho\), with \(\rho\) the binary multiplier above. Thus synchronized and mixed cases are decided for the actual output. At \(r=3\), use the two full binary Grams of equal determinant \(Nh\) from the source. Their cyclic discriminant gives content one, so the same inventory prices the entire cross-isometry list through \(H\). The mixed-output probability for the source remains open.

At the source's permitted ranks \(r\asymp\sqrt{\log N}\), its auxiliary squared norm has logarithm \(O(\sqrt{\log N})\). Writing \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), the prescribed frame class can still be searched in \(\exp(O(Q_N))\) bit work for \(H\le N^{1/4}\exp(O(Q_N))\). This counts the cost of one trial. A factoring bound also requires a lower bound on the probability of a mixed output.

## A ternary section for every supplied equal-norm pair

Let \(N>1\) be odd with \(N\mid M\), and \(\gcd(M/N,N)=1\). Suppose we are given primitive integer vectors \(u,v_{\rm orig}\in\mathbb Z^d\), \(d\ge3\), of squared norm \(M\). Take an integer search bound \(H\ge1\). The following deterministic procedure either returns a proper divisor of \(N\) during construction or produces two binary lattices, their local discriminant generators, and a search of all rational cross-isometries of those lattices with denominator at most \(H\). The total cost is
\[
    O\!\left((1+H^2/\sqrt N)\operatorname{poly}(d,\log(2M),\log(2H))\right)
\]
bit operations. Every mixed sign found at an \(N\)-unit denominator yields a proper factor. This searches a specified family of rational comparisons of the original perpendiculars.

### Aligning the normals

Take gcds of the coordinates of each vector with \(N\). Return any proper factor. Otherwise each vector has an \(N\)-unit coordinate, by primitivity. Apply a coordinate permutation to the second vector to align two such entries, and consider both signs of its aligned entry. The corresponding dot products differ by twice the product of the aligned entries, an \(N\)-unit. Gcd testing therefore gives a proper factor or gives a signed permutation \(P\) for which
\[
                 v=Pv_{\rm orig},\qquad c=u\cdot v,\qquad \gcd(c,N)=1 .
\]
Indeed a tested dot product that shares a prime with \(N\) is either a proper-factor exit or zero modulo \(N\), and their unit difference rules out two zero residues. The Gram matrix of \((u,v)\) has determinant \(M^2-c^2\equiv-c^2\bmod N\), a unit. In particular the two vectors are independent.

### Constructing the third direction

Set \(g=\gcd(M,c)\), so \((g,N)=1\) and \(g\mid M/N\). We first choose \(w_0\bmod g\) whose dot products with both normals are units modulo \(g\). For \(g=1\) take \(w_0=0\). For \(g>1\), compute a unimodular basis matrix \(B\) with \(u^tB=(1,0,\ldots,0)\). Write \(v^tB=(a,b_2,\ldots,b_d)\) and \(b=\gcd(b_2,\ldots,b_d)>0\). Independence ensures \(b>0\), and \(\gcd(a,b)=1\) because \(v\) is primitive. A Bézout combination \(z\) of the last \(d-1\) columns satisfies \(v\cdot z=b,\ u\cdot z=0\).

With \(k=\operatorname{bitlen}(g)\), set \(g_1=\gcd(g,a^k\bmod g)\) and \(t=g/g_1\). Every full prime power in \(g\) whose prime divides \(a\) divides \(g_1\), while every other prime power in \(g\) divides \(t\). For a prime \(\pi\mid g\) dividing \(a\), both \(b\) and \(t\) are units modulo \(\pi\). For \(\pi\nmid a\) dividing \(g\), \(t=0\bmod\pi\). Thus \(a+tb\) is a unit modulo \(g\). Take \(w_0=B_1+t z\bmod g\) with coordinates in \([0,g)\). The required dot products are \(1\) and \(a+tb\bmod g\). Unimodular reduction, Bézout coefficients and modular powering here have polynomial bit cost.

Search \(w=w_0+g\delta\) for
\[
        \delta\in\{0\}\ \cup\ \{e_i,2e_i:1\le i\le d\}
                         \ \cup\ \{e_i+e_j:1\le i<j\le d\}.
\]
Test the determinant of \(\operatorname{Gram}(u,v,w)\) by gcd with \(N\). Return a proper factor or retain a unit determinant. To see that this search succeeds, work at any prime \(\ell\mid N\). The plane of \(u,v\) is nondegenerate modulo \(\ell\), so its orthogonal complement is nondegenerate of dimension \(d-2\ge1\). The Gram determinant as a polynomial in \(w\) is the plane determinant times the squared norm of the perpendicular projection of \(w\). This is a nonzero quadratic polynomial in odd characteristic. The affine substitution \(w_0+g\delta\) preserves nonzeroness. Values at \(0,e_i,2e_i\) recover the constant, linear and square coefficients, and the pair terms recover all mixed coefficients. Some tested determinant is therefore nonzero modulo \(\ell\), yielding a unit or a proper gcd with \(N\). The retained \(w\) has coordinate height at most \(3g\).

### Equal binary determinants and the area estimate

Form the saturated ternary lattice \(L=\mathbb Z^d\cap\operatorname{span}_{\mathbb Q}(u,v,w)\) by integer normal forms. Write \(\Delta=\det\operatorname{Gram}(L)\). The tested Gram determinant is \(\Delta\) times the square of the index of the initial three-vector span in \(L\). Thus \(\gcd(\Delta,N)=1\), and Hadamard's bound gives \(\Delta\le9dM^2g^2\). For each \(s\in\{u,v\}\) the positive gcd of \(\langle s,L\rangle\) divides \(M,c,s\cdot w\), whose gcd is one. Compute \(w_s\in L\) with \(s\cdot w_s=1\) and put \(K_s=L\cap s^\perp\). A basis of \(K_s\) together with \(w_s\) is a basis of \(L\). The squared length of the projection of \(w_s\) onto \(\mathbb R s\) is \(1/M\), so both binary Gram determinants equal \(D=M\Delta\).

The following area calculation also allows noncyclic discriminant groups. Let \(h=\gcd(a,c_1,e)\) for a source binary Gram \(\left(\begin{smallmatrix}a&c_1\\c_1&e\end{smallmatrix}\right)\). In the direct inventory's area calculation, integrality gives \(ay,ey,2c_1y\in\mathbb Z\), hence \(2hy\in\mathbb Z\). The covolume in either matrix branch is consequently at least \(\sqrt D/(2h)\). For each \(\ell\mid N\), the ternary lattice is unimodular locally and its primitive vector has a surjective pairing. Its perpendicular modulo \(\ell\) is the perpendicular to a nonzero isotropic vector in a nondegenerate ternary space and has rank one for its induced quadratic form. Hence \(h\) is prime to \(N\). Since \(h^2\mid D\), \(D/h^2\) is a positive integer multiple of \(N\). The covolume is at least \(\sqrt N/2\). The primitive matrix, square and denominator tests from the direct inventory now give the stated cost. Constructing the lattices and tracking basis changes uses integer matrices of polynomial bit size in the supplied data.

### Discriminant signs and extension to the original perpendiculars

For \(s=u,v\) take \(x_s=s-Mw_s\in K_s\). It is nonzero modulo each prime dividing \(N\) and all its pairings with \(K_s\) vanish modulo \(N\). The binary Gram matrix has one invariant factor prime to \(N\) and its determinant is divisible by \(N\). Thus its kernel modulo \(N\) is a free line, generated by \(x_s\) since it is nonzero at each prime. Moreover \(x_s^2=-M+M^2 w_s^2\). For a cross-isometry \(S\) of denominator \(d_S\) coprime to \(N\), compute \(r\) from \(Sx_u\equiv r x_v\bmod N K_v\) using a Bézout row taking \(x_v\) to one modulo \(N\). In the lattice with all denominators prime to \(N\) allowed, write \(Sx_u=r x_v+Nz\). Comparison of norms modulo \(N^2\) gives \(-M\equiv-r^2M\bmod N^2\). Since \(M/N\) is a unit modulo \(N\), we obtain \(r^2=1\bmod N\). The two roots at each odd prime power are \(\pm1\), so \(\gcd(r-1,N)\) is proper exactly when the signs differ among input primes. These sign labels use the supplied normals, independently of the choices of \(w_s\). A proper gcd in testing \(d_S\) is itself an output.

Write \(E=\operatorname{span}(L)^\perp\). In \(u^\perp\) extend \(S\) by the identity on \(E\) to obtain a map taking \(u^\perp\) to \(v^\perp\). Compose on the target with \(P^{-1}\) to return to \(v_{\rm orig}^\perp\). To bound the full denominator, observe that multiplying the rational projection onto \(\operatorname{span}(L)\) by \(\Delta\) maps ambient integer vectors into \(L\), by the adjugate of its Gram matrix. Applied on \(u^\perp\) this lands in \(K_u\), and the complementary scaled projection is also integral. The full denominator therefore divides \(d_S\Delta\), a unit at all primes of \(N\). The local orthogonal decomposition by \(L\) is integral since \(\Delta\) is a unit there. The same \(x_s\) generates the radical of the whole perpendicular locally, as the other summand is unimodular. Undoing \(P\) carries \(x_v\) to a generator with the original normal \(v_{\rm orig}\) and the same sign. The bound \(H\) applies on the binary section, and the full extension can have larger denominator.

For a small explicit case, take \(N=M=65,\ u=(1,8,0,0)\), \(v_{\rm orig}=(0,0,1,8)\), and permute the latter to \(v=(1,0,0,8)\). With \(w=e_1\), \(L\) is the coordinate span of \(e_1,e_2,e_4\). In the respective bases \((e_4,-8e_1+e_2)\) and \((e_2,-8e_1+e_4)\) both forms are \(\operatorname{diag}(1,65)\). Choosing \(w_u=w_v=e_1\) makes both tags \((0,8)\) in those bases. The isometry
\[
                    S=\frac19\begin{pmatrix}4&-65\\-1&-4\end{pmatrix}
\]
has multiplier \(r=-4/9=14\bmod65\), and \(\gcd(14-1,65)=13\). This verifies a mixed example at cutoff \(H=9\). Universal construction of a searchable section supplies neither an exhaustive inventory on the full perpendiculars nor a lower bound for a mixed outcome over an input law.

An integral example uses \(f=(1,2,6)\), \(g=(6,-6,1)\), and \(u=f\times g=(38,35,-18)\). The vectors \(f,g\) are orthogonal, with squared lengths \(41,73\). Their primitive cross product shows that \(f,g\) are an integral basis of \(u^\perp\cap\mathbb Z^3\), of determinant \(N=2993\). With \(w=(0,-1,-2)\), one has \(w\cdot u=1\), and \(u-Nw\) has coordinates \((1022,-164)\) in this basis. Negating \(f\) and fixing \(g\) acts by \(1680\bmod2993\) on this generator and gives \(\gcd(1679,2993)=73\) at \(H=1\). If the two supplied normals are both \(u\), composing the reflection with the alignment permutation preserves its denominator and the readout. For a uniformly chosen primitive ternary normal, the proportion admitting an improper self-isometry through \(N^{1/4+o(1)}\) is at most \(N^{-1/4+o(1)}\). [Reflection count and sampling law](small-denominator-reflections-on-primitive-ternary-shells.md)
