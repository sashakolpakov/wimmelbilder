# Isotropic flags and ordered frames over an unfactored odd modulus

Let \(R=\mathbb Z/d\mathbb Z\) for a supplied odd integer \(d>1\). Let \(G\) be an invertible symmetric \(t\times t\) matrix over \(R\), and use its bilinear form for all dot products. Supply \(s\ge1\) orthogonal hyperbolic pairs \((l_i,e_i)\), so \(l_i\cdot e_j=\delta_{ij}\) and \(l_i\cdot l_j=e_i\cdot e_j=0\). An isotropic subspace here is a free direct summand on which the bilinear form vanishes. A flag has successive ranks \(1,\ldots,s\), with every inclusion split. The costs below are expected polynomial bit costs in \(t\), the written input, and \(\log(2d)\).

If \(t\ge2s+1\), one can sample exactly uniformly from all such flags, all rank-\(s\) isotropic subspaces, or all ordered isotropic frames spanning them. When \(t=2s\), the input is split. The same operations are available in the determinant component of the displayed reference frame, or in any component specified by a supplied square root of one modulo \(d\). Uniform sampling over *all* maximal components in this split case has a factorization consequence proved below.

The input operation used at each residual rank \(k\ge3\) is an exact uniform isotropic line draw given one hyperbolic pair and an invertible Gram matrix modulo the unfactored \(d\). The following transport construction requires just the returned line and a primitive generator. [Unfactored cyclic lattice neighbours](unfactored-cyclic-lattice-neighbors.md)

## Bases and transport to a sampled line

The orthogonal complement of a supplied hyperbolic pair \(l,e\) is free, has rank \(k-2\), and has invertible Gram matrix. To compute a basis without factoring, lift the two pairing rows to integers and take their Smith form with the right change of basis retained. The pair makes those rows jointly surjective over \(R\). Their two nonzero integer Smith entries are thus units in \(R\), and the remaining columns of the right change of basis give a basis for their common kernel \(W\). Together with \(l,e\) this gives an invertible change of coordinates. The same argument applies to several pairs. More generally a generating matrix of a free direct summand of constant rank \(j\) can be converted to a basis using integer Smith form. Locally its first \(j\) diagonal entries are units and all others vanish modulo each full \(p\)-power in \(d\). The first \(j\) columns of the inverse left change of basis therefore give a basis over \(R\).

Given any primitive generator \(x\) of the returned line, the following algorithm finds \(T\in\operatorname{SO}(G,R)\) with \(Tl=x\). Draw \(w\) uniformly in \(W\) from its basis and set
\[
                   y=e+w-\tfrac12(w\cdot w)l .
\]
Then \(y^2=0\) and \(l\cdot y=1\). Retry until \(x\cdot y\) is a unit. For a prime \(p\mid d\) write \(x=A l+B e+v\) modulo \(p\) with \(v\in W/pW\), using reduction of the free \(R\)-module. The polynomial
\[
                  x\cdot y=A+v\cdot w-\tfrac B2 w^2
\]
is nonzero modulo \(p\). Indeed \(x\) is primitive, \(W\) is nondegenerate of dimension at least one, and \(p\) is odd. A nonzero polynomial of total degree at most two vanishes on at most a \(2/p\) fraction of this finite vector space by the polynomial zero count. Independence of the reductions of \(w\) gives acceptance at least
\[
 \prod_{p\mid d}(1-2/p)
 \ \ge\ (\varphi(d)/d)^3
 \ \ge\ (1+\log_2 d)^{-3}.
\]
The first bound on the right uses \(p\ge3\). For the second, the \(i\)-th smallest prime divisor is at least \(i+1\), giving \(d/\varphi(d)\le\omega(d)+1\). This proof of the runtime uses the prime divisors only in the analysis.

For \(z\) of unit squared norm let \(R_z(a)=a-2(a\cdot z)z/z^2\). This preserves the bilinear form and has determinant \(-1\) by the rank-one determinant identity. Both \((l-y)^2=-2\) and \((y-x)^2=-2y\cdot x\) are units, so
\[
                            T=R_{y-x}R_{l-y}
\]
is defined over \(R\), has determinant \(+1\), and sends \(l\) to \(x\) exactly.

There is a faster transport on the chart where \(x\cdot e\) is a unit. For the normalized generator \(x/(x\cdot e)=l+w-w^2 e/2\), use the triangular isometry \(l\mapsto l+w-w^2 e/2,\ e\mapsto e,\ z\mapsto z-(w\cdot z)e\) on \(z\in W\), with determinant \(+1\). Precomposing with \(l\mapsto(x\cdot e)l,\ e\mapsto e/(x\cdot e)\) gives the originally specified generator. The preceding two-reflection algorithm also works when the chart test fails.

If the line supplier returns a CRT decomposition with a big-chart cofactor and known exceptional prime powers \(p^a\), one can use the triangular map on that cofactor. At each exceptional factor draw a uniform isotropic line \(y\) until both \(l\cdot y\) and \(x\cdot y\) are units, then apply the same two reflections using any generator. Write \(C_p\) for the number of isotropic lines in the nondegenerate rank-\(k\) residual over \(\mathbb F_p\). Each of \(l,x\) has exactly \(p^{k-2}\) lines pairing by a unit, by the affine chart with pairing normalized to one. For either vector an isotropic dual can be formed from a dot-one vector by subtracting half its norm times the original vector. The quadratic zero count gives \(C_p=(p^{k-1}-1)/(p-1)\) at odd \(k\), with an extra term \(\pm p^{k/2-1}\) at even \(k\). At \(k=4\) its maximum is \((p+1)^2\). At \(k\ge6\) even the extra term divided by \(p^{k-2}\) is at most \(p^{-2}\). These formulas yield \(C_p\le p^{k-2}(1+1/p)^2\) for all \(k\ge3\). The union bound thus gives simultaneous unit pairings with probability at least \(2/(1+1/p)^2-1\ge1/8\). Primitive isotropic lines have equal numbers of lifts to \(p^a\) by the unit-gradient lifting equation. Retry independently on each known factor and combine the transport matrices by CRT.

## Exact distributions on subspaces and frames

Remove the hyperbolic pairs from the reference module in their given order, using their successive orthogonal complements as the reference residuals. At stage \(i\), independently draw a uniform line in reference residual rank \(k=t-2(i-1)\), and compute its determinant-one transporter \(T_i\) there. Extend \(T_i\) by the identity on earlier reference pairs. Postmultiply the accumulated isometry by this extension, starting at the identity. At each stage the images of \(l_1,\ldots,l_i\) span the next subspace of the flag. The change of coordinates at stage \(i\) identifies the current quotient \(U_{i-1}^{\perp}/U_{i-1}\) with this reference residual. Rank-\(i\) extensions of \(U_{i-1}\) correspond bijectively to the free isotropic lines of the quotient by taking preimages. In reference coordinates the preimage is the direct sum of \(U_{i-1}\) and a line in the residual. Conversely a split extension admits such a line, using that both subspaces are direct summands of the ambient module. Thus the next flag level is conditionally uniform, with the same number of continuations for every history of that length. This proves the uniform flag assertion when all \(k\ge3\). Each final subspace has the same number of internal flags since it is free of rank \(s\). The terminal subspace is therefore uniform too. Reduce coordinate matrices modulo \(d\) between stages. There are at most \(t\) stages, each using polynomial-size matrices and the stated expected polynomial work.

In the split case \(t=2s\), use this procedure through stage \(s-1\), and take the transported last reference axis \(l_s\) as final line. Over \(R_p=\mathbb Z/p^a\) for any \(p^a\parallel d\), the only isotropic free lines in a split binary plane are the two axes. Indeed a primitive vector \((u,v)\) has one unit coordinate in this local ring, and \(2uv=0\). In the binary residual over \(R\) an extension chooses one axis at each prime. Replacing one by the other is realized by the local swap, of determinant \(-1\) there. All accumulated transporters have determinant \(+1\).

To see intrinsically which extensions these are, write the reference basis as \([U_0,V_0]\), with \(U_0\) the \(l_i\) columns and \(V_0\) the \(e_i\) columns. For any maximal isotropic direct summand with basis matrix \(U\), solve \(U^{\mathsf T}GV=I_s\) and form
\[
                    V'=V-\tfrac12 U(V^{\mathsf T}GV).
\]
Surjectivity follows from primitivity of the column module of \(U\) and invertibility of \(G\). The Gram of \([U,V']\) is the standard hyperbolic Gram, hence these columns form a basis. The isometry taking the reference basis to \([U,V']\) has determinant \(r\) with \(r^2=1\bmod d\). This \(r\) depends only on the span of \(U\). A stabilizer of the reference span is block upper triangular in the reference basis with diagonal blocks \(A,A^{-\mathsf T}\), hence determinant one. Thus the determinant labels the special-orthogonal orbits on maximal subspaces. Above each rank-\((s-1)\) flag the last-axis choices give each determinant root exactly once, since the local swaps give all independent local signs at odd prime powers. The algorithm with fixed last axis is uniform on flags in the component \(r=1\), hence on its maximal subspaces. Given another root \(r\), put \(c=(1+r)/2\) and use the last residual line generated by \(c l_s+(1-c)e_s\). The idempotent \(c\) chooses the first axis where \(r=1\), the second where \(r=-1\). This also covers \(s=1,\ t=2\).

To sample an ordered basis of a resulting subspace uniformly, multiply any of its bases on the right by a uniform matrix in \(\mathrm{GL}_s(R)\). Rejection from uniform matrices by the determinant-unit test succeeds with probability
\[
 \prod_{p\mid d}\prod_{i=1}^s(1-p^{-i})\ \ge\ c_0\varphi(d)/d,\qquad
 c_0=\prod_{p\ {\rm odd}}\prod_{i\ge2}(1-p^{-i})>0 .
\]
The first product follows by counting independent columns over each residue field. The constant is positive because \(\sum_{p,\,i\ge2}p^{-i}<\infty\). One can also sample all corresponding ordered dual isotropic columns uniformly. Draw \(V\) uniformly from the affine space \(U^{\mathsf T}GV=I_s\), using Smith form and free coordinates column by column, then apply the displayed correction to \(V'\). Each valid \(V'\) has exactly the preimages \(V'+UB\) for symmetric matrices \(B=B^{\mathsf T}\). The equal fibers give the claimed uniform law on paired frames.

## Reading the component and the ordinary four-coordinate source

For a uniform sample over *all* maximal isotropic subspaces, compute \(r=\det([U,V'][U_0,V_0]^{-1})\) by the preceding linear arithmetic. The \(2^{\omega(d)}\) possible roots occur equally often. Indeed independent last-axis swaps at the prime-power factors give orthogonal transformations of every determinant by CRT, and their actions biject the components. This counting argument requires no factors to compute \(r\) from a returned subspace. Each mixed sign gives a proper divisor via \(\gcd(r-1,d)\). Consequently the exact probability of a proper divisor is \(1-2^{1-\omega(d)}\). A sampler in one prescribed component returns its prescribed root in this readout.

For the ordinary dot product on four coordinates the reference hyperbolic basis itself can be obtained for every odd unfactored \(d>1\). Acquire an integral primitive quaternion \(q\) of norm \(d\) in expected polynomial bit work. [Primitive four-square seeds for odd norms](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md)

In the basis \(1,i,j,k\) let \(A\) be the integer matrix of left multiplication by \(q\). Norm multiplicativity gives \(A^{\mathsf T}A=dI_4\), \(|\det A|=d^2\), and \(dA^{-1}=A^{\mathsf T}\). At any \(p\mid d\), its image modulo \(p\) is nonzero by primitivity of \(q\), and is stable under right multiplication by \(i,j\). It cannot be one-dimensional, since both right operators would restrict to invertible scalars and would anticommute in odd characteristic. It is totally isotropic for the nondegenerate four-dimensional dot product because \(A^{\mathsf T}A=0\bmod p\). It therefore has dimension exactly two. At the other primes \(A\) is invertible. It follows that its first two integer Smith factors are one. If the positive factors in order are \(a_1,\ldots,a_4\), integrality of \(dA^{-1}\) gives \(a_i\mid d\), and its Smith factors are \(d/a_4,\ldots,d/a_1\). Transposition preserves the factors, giving \((a_1,a_2,a_3,a_4)=(1,1,d,d)\). Thus the image modulo \(d\) is a free rank-two direct summand, and is totally isotropic already modulo \(d\). Extract its two basis columns \(U\) by Smith form, solve for \(V\), and apply the preceding symmetric correction. This constructs a full hyperbolic basis of the ordinary block without factoring the modulus. Disjoint four-coordinate blocks give independent copies of the construction.

In four ordinary coordinates there is also a direct exact sampler for an entire maximal component. Fix a reference primitive norm-\(d\) quaternion \(q_0\), then draw \(q\) uniformly on the primitive signed ordered shell of size \(8\psi(d)\), where \(\psi(d)=d\prod_{p\mid d}(1+1/p)\). This shell law is supplied in expected polynomial bit work. Return \(U_q=\operatorname{im}(A_q\bmod d)\). [Uniform primitive odd shells, §2](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md)

Every \(U_q\) lies in the component of \(U_{q_0}\). Modulo each prime divisor their two planes are right ideals, so their intersection is a right ideal of dimension zero or two by the same anticommutation argument. Equal planes admit the identity as transporter over the residue field. Transverse planes pair perfectly, so use dual bases and interchange two hyperbolic pairs to send one plane to the other with determinant \(+1\). The stabilizer computation shows that the global component root therefore reduces to one at every such prime. Since the prime powers are odd, the root is one modulo \(d\).

Write \(\mathcal O=\mathbb Z+\mathbb Zi+\mathbb Zj+\mathbb Zk\) here for the integral-coordinate order. The lattice \(A_q\mathbb Z^4=q\mathcal O\) contains \(d\mathcal O\) since \(q\bar q=d\). Equality of two planes modulo \(d\) is therefore equality of the integral lattices \(q\mathcal O=q'\mathcal O\). Then \(q'=qu\) with \(u\in\mathcal O\) of norm one, and conversely each of the eight such units gives one generator in the same fiber. Thus the returned law is uniform on \(\psi(d)\) planes. This exhausts its component. Indeed the split four-dimensional form has \((p+1)^2\) isotropic lines over \(\mathbb F_p\). Each has \(p^{2(a-1)}\) lifts as a line modulo \(p^a\), by the unit-gradient equation and division by the number of unit generators. The total number of lines modulo \(d\) is consequently \(\psi(d)^2\). Every line extends uniquely in the specified component, and each free maximal plane contains \(\psi(d)\) lines, by counting primitive vectors in \(R^2\) modulo unit scaling. All the cardinalities in this argument certify the output distribution without being evaluated by the sampler.

## Intersection ranks in one prescribed maximal component

Let \(E\) be a fixed maximal totally isotropic \(s\)-plane in a split quadratic space of dimension \(2s\) over \(\mathbb F_p\), with \(p\) odd. Draw \(U\) uniformly in a prescribed determinant component. If \(j=\dim(E\cap U)\), the determinant sign of a transporter \(E\to U\) is \((-1)^{s-j}\). Thus the relative component prescribes one parity of \(j\). For each \(0\le j\le s\) of that parity its probability is
\[
 \pi_{p,j}=
 \frac{{s\brack j}_p\,p^{(s-j)(s-j-1)/2}}
      {\prod_{i=1}^{s-1}(1+p^i)} .
\]

Indeed choose \(J=E\cap U\) as a \(j\)-plane of \(E\), in \({s\brack j}_p\) ways. In the split quotient \(J^\perp/J\), the space \(U/J\) must be transverse to \(E/J\). Choose hyperbolic coordinates there. The possible spaces transverse to \(E/J\) are precisely the graphs over its chosen dual of alternating \((s-j)\)-by-\((s-j)\) matrices. There are \(p^{(s-j)(s-j-1)/2}\) choices, giving distinct preimages \(U\). For the sign, extend a basis of \(J\) to one of \(E\) and choose the dual hyperbolic basis. Swap the last \(s-j\) pairs, then apply the unipotent graph isometry on those pairs. The determinant is \((-1)^{s-j}\). Any two transporters differ by a stabilizer of \(E\), whose determinant is one.

To sum the numerators, write \(k=s-j\). The expansion of \(\prod_{i=0}^{s-1}(1+z p^i)\) has coefficient \({s\brack k}_p p^{k(k-1)/2}\) at \(z^k\), as follows from the Gaussian binomial recurrence. At \(z=-1\) the product vanishes, so both parity sums equal half its value at \(z=1\), giving the denominator above. The estimate
\[
 {s\brack j}_p\le
 \frac{p^{j(s-j)}}{\prod_{i=1}^j(1-p^{-i})}
 \le 2p^{j(s-j)}
\]
is uniform in \(s,j\), since \(\prod_{i\ge1}(1-p^{-i})\ge1-\sum_{i\ge1}p^{-i}\ge1/2\). The denominator is at least \(p^{s(s-1)/2}\), hence \(\pi_{p,j}\le 2p^{-j(j-1)/2}\). In even parity the probability of \(j>0\) is at most \(2p^{-1}/(1-p^{-5})\). In odd parity the probability of \(j>1\) is at most \(2p^{-3}/(1-p^{-7})\). These follow by summing along successive admissible values spaced by two.

For squarefree \(d=pq\) with distinct odd primes, use the unfactored-modulus frame sampler twice independently with prescribed, globally synchronized components. Conditional on the first space \(E\), the two reductions of \(U\) are independent uniform local spaces in their prescribed components, by CRT. The relative parity is the same at both primes. Compute the integer Smith factors of a lift of the concatenated basis matrix \([E\ U]\) and take their gcds with \(d\), including zero factors. At a prime \(\ell\mid d\), the number of factors prime to \(\ell\) is the rank \(2s-j_\ell\). Since the Smith factors form a divisibility chain, some gcd is proper exactly when \(j_p\ne j_q\). The exact split probability from this test is therefore
\[
                 1-\sum_{j\ \mathrm{admissible}}\pi_{p,j}\pi_{q,j}.
\]
A split requires at least one local jump above the common minimum. For balanced primes \(p,q\asymp\sqrt d\) the probability is \(O(d^{-1/2})\) for even parity and \(O(d^{-3/2})\) for odd parity, uniformly in the rank. These estimates concern the concatenated-matrix Smith-rank test. At repeated prime powers deeper Smith valuations can give further gcds even when the reduced ranks agree. A supplied mixed component root already exposes a proper gcd before either space is drawn.
