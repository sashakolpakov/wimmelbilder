# Components of integral frames and rational spinor norms

Let \(\Lambda\) be an integral unimodular lattice of rank \(2h\ge2\), with pairing \(B\) and squared norm \(Q(x)=B(x,x)\). Let \(A,A'\) be integral endomorphisms with common positive odd multiplier \(N>1\), so \(B(Ax,Ay)=B(A'x,A'y)=NB(x,y)\). Write \(C=A\Lambda,\ C'=A'\Lambda\). Both contain \(N\Lambda\), since the adjoints are integral and \(AA^*=A'A'^*=NI\). Assume \(U=C/N\Lambda,\ U'=C'/N\Lambda\) are free maximal isotropic direct summands of rank \(h\). Thus \(C,C'\) are the full preimages of these planes.

Fix \(p\mid N\), put \(a=v_p(N)\), and let \(L=\Lambda\otimes\mathbb Z_p\). The reductions of the two planes modulo \(p^a\) have an integral orthogonal transporter \(\Omega\in O(L)\). To see this, extend a basis \(E\) of either plane to a hyperbolic basis modulo \(p^a\). Choose dual columns \(F\) with \(E^tBF=I\), and replace \(F\) by \(F-E(F^tBF)/2\). The paired Gram matrix is the standard hyperbolic matrix \(H\). Lift the basis to \(\mathbb Z_p\). Given Gram error \(p^n D\) at depth \(n\ge a\), postmultiply by \(I-p^n H^{-1}D/2\) to gain a digit. The limit gives an exact hyperbolic basis preserving the given plane modulo \(p^a\). Comparing two such bases gives \(\Omega\). The determinant \(\delta_p=\det\Omega\in\{\pm1\}\) depends only on the planes. A stabilizer reduces in an adapted basis to block upper triangular form with diagonal blocks \(M,M^{-t}\). Its determinant is one modulo \(p^a\), hence one over \(\mathbb Z_p\). [Maximal isotropic frame components](isotropic-frames-over-unfactored-moduli.md)

## Spinor parity of the comparison

For an isometry \(g\) over \(\mathbb Q_p\), let \(\nu_p(g)=v_p(\operatorname{sn}_Q(g))\bmod2\). The spinor norm is the product of the \(Q(v)\) in any expression of \(g\) as a product of reflections \(R_v(x)=x-2B(x,v)v/Q(v)\), taken modulo squares. It is a homomorphism, and the parity of the number of factors is \([\det g=-1]\). The spinor square class of a rational isometry gives this same local parity after base change. Two consequences follow directly. Scaling \(Q\) by \(c\) multiplies the spinor norm on \(g\) by \(c^{[\det g=-1]}\) modulo squares. Since \(AR_vA^{-1}=R_{Av}\), conjugation by a similitude of multiplier \(N\) multiplies the spinor norm by \(N^{[\det g=-1]}\). [Miranda and Morrison, Chapter I, Theorems 9.10 and 10.2](https://web.math.ucsb.edu/~drm/manuscripts/eiqf.pdf#page=37)

Every isometry of an odd-prime unimodular \(\mathbb Z_p\)-lattice is a product of reflections with unit squared norms. Choose a vector \(v\) of unit norm from an orthogonal basis with unit norms, obtained by successively splitting off unit vectors in the nondegenerate reductions. For \(w=gv\), the sum \(Q(v-w)+Q(v+w)=4Q(v)\) is a unit, so one summand is a unit. In the first case \(R_{v-w}\) takes \(v\) to \(w\); in the second use \(R_wR_{v+w}\). Undo that transporter and continue on the unimodular complement of the fixed \(v\). In particular \(\nu_p(g)=0\) on \(O(L)\).

Set \(S=A'A^{-1}\in O(\Lambda_{\mathbb Q})\). Both \(S\) and \(\Omega\) take \(AL\) onto \(A'L\), the latter by the full-preimage property. Hence \(g=\Omega^{-1}S\) preserves \(AL\). The form \(Q/N\) on \(AL\) is unimodular, since \(A\) identifies it with \((L,Q)\). Its spinor parity on \(g\) is zero. Returning to \(Q\), and using \(\nu_p(\Omega)=0\), gives
\[
              \nu_p(S)=a[\delta_p\det S=-1]\pmod2.                 \tag{1}
\]
At odd \(a\) the component is \(\det S\,(-1)^{\nu_p(S)}\). At even \(a\) the identity asserts that the spinor valuation is even.

## Cyclic neighbors and two-sided changes

Suppose \(T\) is a rational isometry identifying a cyclic \(d\)-neighbor of \(\Lambda\) with \(\Lambda\) in either direction. Both intersection quotients are cyclic of order \(d\). At every odd prime,
\[
                           \nu_p(T)=v_p(d)\pmod2.                  \tag{2}
\]
For \(b=v_p(d)=0\) this is the unimodular result. For \(b>0\), write \(J\) for the local neighbor, \(I=J\cap L\), and choose \(v\in J\) generating \(J/I\). Then \(w=p^b v\) is primitive in \(L\), for otherwise \(p^{b-1}v\in I\). Also \(Q(w)\in p^{2b}\mathbb Z_p\). By inclusion and equal index, \(I\) is the kernel of \(B(w,\cdot)\bmod p^b\) in \(L\). Lift \(w\bmod p^{2b}\) to \(e\in L\) with \(Q(e)=0\): its derivative \(2B(w,\cdot)\) has a unit coordinate, so successive corrections solve a single linear digit equation. Thus \((e-w)/p^b\in p^bL\subset I\). Choose \(f\) with \(B(e,f)=1\) and subtract \(Q(f)e/2\) to make \(f\) isotropic. With \(W=\langle e,f\rangle^\perp\) in \(L\),
\[
       J=I+\mathbb Z_p(e/p^b)=\mathbb Z_p p^{-b}e+\mathbb Z_p p^bf+W .
\]
The isometry scaling \(e,f\) by \(p^{-b},p^b\) and fixing \(W\) is \(R_{e+p^bf}R_{e+f}\). The product of its two reflection norms is \(4p^b\). This map takes \(L\) to \(J\), and every other identification differs, up to inversion, by an integral isometry of \(L\). This proves (2) and exhibits local elementary divisor exponents \(-b,0,\ldots,0,b\). [Embedded cyclic neighbors](unfactored-cyclic-lattice-neighbors.md)

If \(A'=T_2 A T_1^{-1}\) with cyclic indices \(d_i\), then \(S=T_2(AT_1^{-1}A^{-1})\) has determinant \(\det T_2\det T_1\). The multiplier rule gives \(\nu_p(S)=v_p(d_2)+v_p(d_1)+a[\det T_1=-1]\bmod2\). Equation (1) becomes
\[
 \begin{array}{ll}
 \delta_p=\det(T_2)(-1)^{v_p(d_1)+v_p(d_2)},& a\ {\rm odd},\\
 v_p(d_1)+v_p(d_2)\equiv0\bmod2,&a\ {\rm even}.
 \end{array}                                                       \tag{3}
\]

## A depth bound beyond the parity identity

Write \(b_i=v_p(d_i)\). If \(b_1+b_2<a\), then \(\delta_p=\det T_2\), also at even \(a\). To prove the bound, choose a hyperbolic basis \(e_1,\ldots,e_h,f_1,\ldots,f_h\) adapted to \(U\) as above, and let \(D_h=\bigwedge^h L\). For the top exterior generator \(\epsilon\) of this basis define the Hodge operator by \(x\wedge *y=B_h(x,y)\epsilon\), where \(B_h\) is the induced pairing by determinants. In this basis \(*\) is integral and \(*^2=(-1)^{h^2}\det H=1\), as follows by applying the defining pairing to complementary basis wedges. On \(E_0=e_1\wedge\cdots\wedge e_h\), it acts by a sign: only the all-\(f\) wedge pairs nontrivially with \(E_0\). Choose the sign of \(\epsilon\) to give \(*E_0=E_0\). The projections \(P_\pm=(I\pm *)/2\) are integral. For any isometry \(T\), the defining pairing and its action on the top wedge give \(*\bigwedge^h T=(\det T)(\bigwedge^h T)*\).

The lattice \(AL\) is spanned by all \(e_i,p^af_i\). Every \(h\)-fold basis wedge other than \(E_0\) is divisible by \(p^a\) in \(D_h\). Therefore \(P_-(\bigwedge^h A)D_h\subset p^aD_h\). The elementary divisors above show that \(p^{b_i}\bigwedge^hT_i\) and \(p^{b_i}\bigwedge^h T_i^{-1}\) are integral. Commuting the projection past \(T_2\) yields
\[
       P_{-\det T_2}(\bigwedge^h A')D_h\ \subset\ p^{a-b_1-b_2}D_h .
\]
If \(a>b_1+b_2\), that projection vanishes modulo \(p\). The reduction of \((\bigwedge^h A')D_h\) is the nonzero line \(\bigwedge^h(U'\bmod p)\). Transport by \(\Omega\) puts it in the \(\delta_p\) eigenspace, so its eigenvalue must equal \(\det T_2\).

The strict inequality is sharp. For any integer \(j\ge1\), take \(p=5,\ N=5^{2j}\), \(\pi=2+i\), and \(\Lambda=\mathbb Z[i]^h\) with the sum of ordinary squared norms. Take \(A\) to be multiplication by \(\pi^{2j}\) on every block and \(V\) to be multiplication by \((\bar\pi/\pi)^j\) on the first block and the identity on the others. The two relatively prime Gaussian primes \(\pi,\bar\pi\) split that block over \(\mathbb Z_5\), with valuations \(+j,-j\) for the two components of \(V\). Away from 5 it is integral and invertible. Thus \(V^{\pm1}\) are rational isometries of cyclic index \(5^j\), with determinant \(+1\). Set \(T_1=V^{-1}\). For \(T_2=V^{-1}\) the output is \(A'=A\). For \(T_2=V\), the first block of \(A'\) is multiplication by \(\bar\pi^{2j}\) and all others are unchanged. Each frame has the stated free maximal plane: on each split block its local elementary divisors are \(1,5^{2j}\) up to units. Complex conjugation on the first block alone carries \(A\Lambda\) to this latter \(A'\Lambda\) and has determinant \(-1\). The two choices attain opposite components with the same index valuations \(b_1+b_2=a\) and the same determinants. [Contained-line changes of actual four-frames](contained-line-mutations-of-integral-four-frames.md)

## Recovering factors from a written chain

For arbitrary products of written cyclic-neighbor identifications on the two sides, use their products for \(T_2,T_1\) and put \(D=\prod d_i\) over both lists. Inversion and orthogonal conjugation preserve spinor parity, and multiplication adds it. Thus (3) uses \(v_p(D)\) and the single common target-side determinant. Products of the exterior denominator bounds likewise give the strict-depth conclusion if the sum of all the local index valuations is less than \(a\). Only the initial and final frames need satisfy the plane hypotheses when the chain is presented as an equality of rational maps. To compute index parity for identical steps repeated with a binary multiplicity, include the index in \(D\) once precisely for odd multiplicity. The strict-depth test uses the actual full sum.

When \(N\) is squarefree, initialize \(D_0=D,\ H_0=1\). Take \(g_j=\gcd(D_{j-1},N)\) successively, stopping at one, and set \(D_j=D_{j-1}/g_j,\ H_j=H_{j-1}g_j/\gcd(H_{j-1},g_j)^2\). The \(j\)-th layer contains exactly the primes of \(N\) with \(v_p(D)\ge j\). The update takes the symmetric difference of prime supports, so the final \(H\) is exactly the divisor of \(N\) supported at odd \(v_p(D)\). Mixed signs give a proper factor using polynomially many bit operations in the written indices and \(N\).

For general odd \(N\), there is a factor test if two primes of **odd depth in \(N\)** have different signs. Compute pairwise coprime bases \(b_i>1\) and nonnegative exponents \(n_i,m_i\) with \(N=\prod b_i^{n_i},\ D=\prod b_i^{m_i}\). Start with \(N,D\), dropping ones and merging equal bases. Split any overlapping pair \(x,y\) into \(\gcd(x,y),x/\gcd(x,y),y/\gcd(x,y)\), updating both exponent lists, again dropping ones and merging equal bases. Each split decreases the logarithm to base two of the product of distinct current bases by at least one; the common factor is at least two. Thus this costs polynomial bit work. For \(p\mid b_i\) with \(v_p(N)\) odd, \(v_p(b_i)\) is odd and \(v_p(D)\equiv m_i\bmod2\). The product of \(b_i^{n_i}\) over odd \(m_i\) therefore separates any two such primes with different signs. The construction uses the supplied indices and gives no probability that a frame chain with mixed signs will be found.

## One ramified axis

An actual local integral isometry \(g\) of \(K=K_0\perp\mathbb Z_p z\), with \(K_0\) unimodular and \(Q(z)=p^a u\) for \(a>0\) and a unit \(u\), has a related identity. The radical modulo \(p^a\) is generated by \(z\). Match the unit basis columns of \(K_0\) to their images by the unit-norm reflections used above, successively in the complements of the columns already matched. Each reflection fixes the radical modulo \(p^a\) since the radical pairings vanish there. The leftover isometry fixes \(K_0\) pointwise and therefore sends \(z\) to \(\rho_p z\) with \(\rho_p=\pm1\). This is the original scalar action on the radical. When \(\rho_p=-1\), the leftover reflection has squared norm \(p^a u\). Consequently \(\nu_p(g)=a[\rho_p=-1]\bmod2\). For an actual comparison of two such lattices using a rational reference locally integral in both directions, apply the identity to the automorphism obtained by composing with the inverse reference. Multiplying by the reference's generator action restores that of the comparison. [Prescribed signs and the cross-lattice reference](ramified-orthogonal-frames-with-a-discriminant-sign.md)

## Unequal elementary divisors on the two sides

Keep one prime \(p\mid N\) and the actual two-sided relation \(A'=T_2AT_1^{-1}\). Assume the two rational isometries \(T_1,T_2\) have cyclic intersection quotients at this prime, of respective local orders \(p^{b_1},p^{b_2}\), allowing \(b_i=0\). The independent reviewer's interpolation argument gives a further sign in every even rank:
\[
                 b_1\ne b_2\quad\Longrightarrow\quad
                          \delta_p=-\det T_2.                       \tag{4}
\]
The cyclicity condition here applies to the endpoint maps themselves. For a chain, (4) applies if its two product maps satisfy this condition with their actual elementary divisors. The sum of the individual step valuations alone suffices for the earlier chain parity and strict-depth tests.

Use hyperbolic coordinates of \(L\) adapted to \(AL\), and put \(A_t=\operatorname{diag}(I_h,p^t I_h)\) for integral \(0\le t\le a\). Then \(A_t\) has multiplier \(p^t\), and \(A_aL=AL\). Thus \(P=A_a^{-1}A\) belongs to \(\mathrm{GL}(L)\) and has unit multiplier \(N/p^a\). Also \(K=A^{-1}\Omega^{-1}A'\in O(L)\), since \(\Omega\) takes \(AL\) onto \(A'L\). Define
\[
            T=PKT_1P^{-1},\qquad T(t)=A_t T A_t^{-1}.
\]
Conjugating an isometry by a similitude preserves orthogonality. Both multiplication by \(K\) and conjugation by the integral invertible \(P\) preserve elementary divisors. Consequently \(T(0)=T\) is cyclic of depth \(b_1\). At the other endpoint,
\[
             T(a)=A K T_1 A^{-1}=\Omega^{-1}T_2
\]
is cyclic of depth \(b_2\), and \(\det T=\delta_p\det T_2\).

Let \(B(t)\) be the maximum of zero and the pole orders (negative valuations) of all nonzero square minors of \(T(t)\), and \(k(t)\) the analogous maximum for entries. Each minor with row set \(I\) and column set \(J\) is its value at zero times \(p^{t(e(I)-e(J))}\), where \(e(I)\) counts the rows in the last \(h\) positions. Thus \(B(t)\) extends to the maximum of finitely many affine functions of real \(t\), which is convex. The zero function is included. For entries the slopes are \(0,\pm1\), so \(k(t)\) is 1-Lipschitz. Real interpolation here uses only affine functions of valuations.

At integer \(t\), \(B(t)\) is the sum of the absolute values of all negative Smith exponents of \(T(t)\). Indeed, the least valuation of the minors of order \(j\) is the sum of the \(j\) smallest exponents, by invariance of the determinantal ideals under invertible integral row and column operations. The quantity \(k(t)\) is the absolute value of the most negative exponent, or zero if all are nonnegative. The entire exponent multiset is symmetric about zero: the inverse of an orthogonal matrix is its transpose conjugated by the unimodular Gram matrix. It follows that \(B(t)=k(t)>0\) gives exactly one negative and one positive exponent, hence cyclic quotients, while \(B(t)=k(t)=0\) gives an integral automorphism. At the endpoints \(B(0)=k(0)=b_1\) and \(B(a)=k(a)=b_2\). In particular \(|b_1-b_2|\le a\).

Suppose \(b_2>b_1\). By convexity, \(B(a-1)\le b_2-(b_2-b_1)/a<b_2\), so \(B(a-1)\le b_2-1\) by integrality. Also \(B(a-1)\ge k(a-1)\ge b_2-1\). Hence \(T(a-1)\) has cyclic depth \(b_2-1\), including depth zero. Its spinor valuation parity differs from that of \(T(a)\) by one, by (2). But \(T(a)=A_1T(a-1)A_1^{-1}\), and conjugation by multiplier \(p\) changes parity by \([\det T=-1]\). Therefore \(\det T=-1\), proving (4). For \(b_1>b_2\), convexity at \(t=1\) and Lipschitz continuity from \(t=0\) give \(B(1)=k(1)=b_1-1\). The same comparison with \(T(0)\) proves (4) again. In either case, (1)–(3) and the strict-depth bound also require
\[
               b_1+b_2\equiv a\bmod2,\qquad
               |b_1-b_2|\le a\le b_1+b_2 .
\]

### Gcd tests for general odd \(N\)

For two supplied cyclic indices \(d_1,d_2\), carry their exponents separately through the preceding gcd-free splitting procedure, starting with \(N,d_1,d_2\). It produces pairwise coprime bases \(q\) and triples \((\alpha,\beta_1,\beta_2)\) with these three exponents in the respective integers. At any \(p\mid q\) put \(w=v_p(q)\). Then \(a=w\alpha,\ b_i=w\beta_i\). For every block with \(\alpha>0\), the consequences are as follows.

* If \(\beta_1\ne\beta_2\), the entire block has \(\delta_p=-\det T_2\).
* If \(\beta_1+\beta_2<\alpha\), the entire block has \(\delta_p=\det T_2\). With the endpoint hypotheses these first two cases cannot overlap.
* For \(\beta_1=\beta_2\) and \(\beta_1+\beta_2\ge\alpha\), all primes with odd \(w\alpha\) have \(\delta_p=\det T_2\) by (3). The displayed tests leave the signs at even \(w\alpha\) undetermined in this last case.

The first two conditions are decidable directly from the integer exponent triples. The oddness of \(w\) inside a composite base is not supplied. Distinct bases dividing \(N\) already split it, and so does a base with \(1<q<N\), also if \(N=q^\alpha\) with \(\alpha>1\). Thus if this gcd splitting returns no proper factor, \(N\) itself is the sole relevant base, with \(\alpha=1\). For unequal index exponents all signs then equal \(-\det T_2\). If both exponents vanish all signs equal \(\det T_2\). If both equal a positive integer, all odd-depth signs equal \(\det T_2\); a sign difference escaping these tests must involve an even-depth prime of \(N\). The congruence and size tests above are necessary conditions on actual frames. They do not produce a pair or an identification with mixed signs.
