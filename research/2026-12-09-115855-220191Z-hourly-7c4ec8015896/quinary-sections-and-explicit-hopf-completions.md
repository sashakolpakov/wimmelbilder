# Quinary sections and explicit Hopf completions

9 December 2026. Publication manuscript. A supplied primitive physical quaternion column gives an explicit rank-five integral shell. Its original and globally opposite maximal-isotropic completions each have ten physical points, and both ten-point lists are acquired. An exact uniform draw from the UNRESTRICTED shell would factor every odd input with at least two distinct prime divisors with probability at least1/11. This is a precise remaining normalized operation, not an acquired shell sampler. Sparse output, fixed dimension and exact lattice arithmetic do not supply its enumeration invoice. No arithmetic experiment was used.

The acquired primitive physical column and companion are from [Real complement comparisons for physical quaternion companions](real-complement-comparisons-for-physical-quaternion-companions.md),9568 bytes,SHA256 `e1ff393fcb38582cbfb25b05c6f5bd918b49d83225bbe46f322ec0a5fc5be6c2`. The exact lattice lift of a maximal label is [Full real eight-frames and orthogonal component readout](full-real-eight-frames-and-orthogonal-component-readout.md),10494 bytes,SHA256 `6ea42892262c83ce63967391245de2ed0a004df9f2af06a43a30f136af3b63c8`. The supplied-component physical half-frame supplier and constant384 completion fiber are [Free real half-frames](free-real-half-frames-and-component-conditioned-sampling.md),10786 bytes,SHA256 `da528f39f2fc1d08549a30c35861e169f47a5a3a189d0a0969ed2c1b1111147c`. Their previously reviewed results are unchanged.

The more general [Oriented completion of a saturated three-frame](saturated-frame-completion-with-a-fixed-orientation.md),7871 bytes,SHA256 `0f4c6fd16fc0fb12afb5da67ef27780148a48bdccf2a498011f5d8a853bd0f9b`, already acquires the two synchronized completions. The new explicit formula below lists their points in this quaternionic case and isolates the unrestricted physical-shell normalization; it is not a new general three-frame completion theorem.

## 1. The actual rank-five lattice and its correlated five-square equation

Let N>1 be odd, O the Hurwitz order, O_L its integer-coordinate suborder, and h(a,b)=sum conjugate(a_i)b_i. Supply physical columns v,w in O_L^2 satisfying

    h(v,v)=h(w,w)=N, h(v,w)=0, h(v,O^2)=O.             (1)

Such a pair is genuinely acquired in expected polynomial bit work by the first dependency. Define the real integer three-frame and its complement

    B=(v,vi,vj), F=im(B mod N),
    K={x in Z^8:B^t x=0}, S_K={x in K:|x|^2=N}.        (2)

Order primitivity makes the real map q to vq injective modulo every p dividing N: in the odd split matrix chart the four-by-two Morita stack of v has rank two, hence has a left inverse. Thus B has rank three at those primes. Away from N its Gram N I_3 is a unit. Its integer column lattice is saturated, and ordinary unimodular complement duality gives

    rank K=5, det K=N^3.                              (3)

The five physical vectors vk,w,wi,wj,wk are mutually orthogonal of norm N. Their span has determinant N^5 and index N in K. The index is relevant: K is not being replaced by this displayed diagonal sublattice.

An exact graph description preserves the full lattice. Compute z_0 in O^2 with h(v,z_0)=1 by integer normal forms, and put g=h(w,z_0), using its residue modulo NO in congruences. Since (v,w)(v,w)*=N I_2,

    N z_0=v+w g,   |g|^2=-1 modulo N.                 (4)

The Hermitian kernel of v is wO: w is a norm-N generator of the primitive kernel line. Consequently, for arbitrary a,q in O,

    (v a+w q)/N belongs to O^2
       if and only if q=g a modulo NO.               (5)

Indeed every z in O^2 has z-z_0 h(v,z) in wO, proving necessity; writing q=g a+Nq_0 proves sufficiency. All these operations have polynomial bit cost, and no factorization of N enters.

For x in K, h(v,x)=k t with an INTEGER t=(vk) dot x, and q=h(w,x) lies in O_L. Equations(4)--(5) give the exact physical bijection

    S_K <--> {(t,q) in Z times O_L:
          t^2+|q|^2=N^2, q=g k t modulo NO},
    x=(vk t+w q)/N.                                  (6)

For the reverse implication, the displayed numerator has integer real coordinates and denominator the ODD integer N. Condition(5) makes it Hurwitz-integral; a rational number with odd denominator cannot be a strict half-integer, so x is physical. Orthogonality to B and the norm follow directly. The congruence lattice in(6) has index N^4 in Z^5: each residue of t fixes all four residues of q. This differs from the index N of the displayed physical diagonal sublattice in K. Formula(6) is a correlated five-square shell, not an unrestricted four-square completion, and sampling t first does not acquire the correct marginal on t.

## 2. Five Clifford matrices acquire the opposite ten points

Use the following five quaternion-Hermitian two-by-two matrices:

    Gamma_0=diag(1,-1),
    Gamma_a=[[0,a],[conjugate(a),0]], a=1,i,j,k.         (7)

They have integer real entries, Gamma_i^2=I, and

    Gamma_i Gamma_j+Gamma_j Gamma_i=0, i not equal j.

For distinct off-diagonal matrices this follows from
a conjugate(b)+b conjugate(a)=0 and its conjugate for distinct members of1,i,j,k. Gamma_0 anticommutes with every off-diagonal matrix. Define

    x_i=Gamma_i v k, t_i=h(v,Gamma_i v), i=0,...,4.      (8)

Each t_i is real because Gamma_i is Hermitian, hence is an integer. Then h(v,x_i)=t_i k, so x_i lies in K. Skew-Hermiticity of Gamma_i Gamma_j gives

    x_i dot x_j=N delta_ij,
    (vk) dot x_i=t_i.                                 (9)

These are five physical vectors, calculated by signed coordinate permutations and additions only. Writing v=(a,b), their Hopf coordinates are

    t_0=|a|^2-|b|^2,
    t_c=2 Re(conjugate(a)c b), c=1,i,j,k,
    sum_i t_i^2=(|a|^2+|b|^2)^2=N^2.                  (10)

The four real coefficients in the second line have squared sum4|a|^2|b|^2, proving the last identity.

The five t_i are jointly unimodular modulo N. Suppose they all vanish modulo an odd p dividing N. Equation(10)'s first two block norms have both their sum and difference zero, so |a|^2=|b|^2=0. The four off-diagonal coordinates say a conjugate(b)=0. Therefore v v*=0 in the split quaternion matrix algebra. This is impossible: the Morita stack V of v is an injective four-by-two matrix, its symplectic adjoint V* is a surjective two-by-four matrix, and V V* has rank two. This proves

    gcd(N,t_0,...,t_4)=1.                             (11)

Put L_0=im(v O_L mod N). It is a free maximal isotropic four-plane containing F. At each odd prime power there are exactly two free maximal isotropic planes containing F, since F^perp/F is a split binary plane. The full integer matrix

    A=(v,vi,vj,x_0,...,x_4)

has Gram N I_8 and rank four modulo every p dividing N. Indeed(11) gives some t_i unit modulo p, so x_i is independent of F and is outside L_0, whose pairing with vk vanishes. The Gram bounds the isotropic rank by four. Thus A belongs to the free full-frame law. Its image L_1 is the OTHER extension of F at every prime power. This is the globally opposite label, with no unknown local sign selected.

In the standard lift Lambda_(L_1)=N^(-1){z in Z^8:z mod N in L_1}, with bilinear form N times the ordinary dot product, A/N is an orthonormal basis. Its residual complement after the first three unit vectors is Z^5. Consequently

    {x in S_K:x mod N in L_1}={+/-x_0,...,+/-x_4}.       (12)

This is an exact ten-point list, not just ten points in a larger fiber. The same argument for L_0, or the primitive companion count, gives its ten-point list: +/-vk and the eight physical norm-N quaternion companions of v. Both lists are acquired in polynomial bit work.

## 3. At most twenty points fail the gcd test

For ANY x in S_K compute the integer t=(vk) dot x. Cauchy gives |t|<=N. If N divides t, the cases t=+/-N give x=+/-vk. The case t=0 is exactly h(v,x)=0 and has the eight physical companions just described. Thus

    #{x in S_K:gcd(t,N)=N}=10.                        (13)

If t is a unit modulo N, the residue of x belongs to L_1. To see this over each Z/p^a, choose the two isotropic axes of F^perp/F, with the first generated by vk. Pairing with vk is a unit multiple of the second coordinate. A unit t makes that second coordinate a unit; the isotropy equation then forces the first coordinate to be zero. Thus x is on the other axis, including every repeated prime-power digit. Equation(12) gives

    #{x in S_K:gcd(t,N)=1}<=10.                       (14)

Every other x gives a proper factor gcd(t,N). In particular this classification does not require squarefree N and does not assume that every shell point extends F freely.

When N has at least two distinct prime divisors, there is at least one successful signed pair. Choose, for the existence proof, a maximal label L extending F that equals L_0 at one prime power and L_1 at another. The finite split binary quotient admits this CRT choice. Its physical lift is odd unimodular rank eight, hence Z^8 by the frozen full-frame source. The three units B/N split off, leaving Z^5. Write its five orthonormal units as y_j/N, so y_j belongs to S_K.

At a prime power where L=L_0, all t(y_j) vanish modulo that prime power. At a prime where L=L_1, at least one t(y_j) is a unit modulo that prime: the columns B,y_1,...,y_5 span L and the pairing with vk is surjective on its opposite binary axis. The corresponding y_j therefore gives a proper gcd. Its negative does too. Combining this with(13)--(14), uniform sampling on the FINITE set S_K would have success at least

    2/(20+2)=1/11.                                   (15)

No mixed label was acquired in this argument. It proves that the target shell contains factor witnesses, while the two explicit ten-point sublists alone need not contain one. Their Hopf-coordinate gcds can always be tested; no all-input probability lower bound for those explicit tests is asserted.

An unrestricted exact uniform S_K supplier with expected work bounded by the all-input quarter target would consequently give verified factorization at that target, after prime/perfect-power preprocessing and recursion. A supplier with sufficiently small total-variation error has the analogous constant success. This statement is a reduction to a concrete remaining normalized operation, not a claim to have supplied that operation or its normalizer.

## 4. Sparse shells still need an actual algorithm

For squarefree N there are only2^omega(N) maximal labels containing F. Every x in S_K belongs to at least one of them: in the split binary quotient over each field its isotropic residue is on one axis, or is zero and permits either. Each label contributes exactly ten points by its Z^5 residual unit shell. Hence

    |S_K|<=10 times2^omega(N), N squarefree.            (16)

This bound is NOT used in(15), and it is not asserted for repeated prime powers; over Z/p^a a nonprimitive isotropic vector need not lie on either free axis. It also supplies no polynomial-bit enumeration algorithm. In fact the entire ball in K contains at least7N/12 lattice points. Let L_diag be the norm-N orthogonal sublattice generated by vk,w,wi,wj,wk. The group K/L_diag has odd order N. In each of its N cosets choose the unique representative whose five coefficients in this orthogonal basis lie in[-1/2,1/2). Each coefficient, under the uniform coset law, is uniform on a finite odd cyclic subgroup of R/Z, of some order d dividing N. Its centered mean square is(d^2-1)/(12d^2)<=1/12. Thus the mean squared norm of these N distinct representatives is at most5N/12. Markov's inequality leaves at least7N/12 of them in the ball |x|^2<=N.

Consequently literal full-ball enumeration has an Omega(N) output inventory, even when the exact boundary shell is small. This is a count of that explicit inventory, not a lower bound for other algorithms. Exact SVP, CVP, a prescribed-component standardization, or the384-way extension of a WRITTEN free half-frame does not by itself acquire S_K.

Formula(6) preserves the remaining correlation in physical coordinates. Formula(12) acquires the globally opposite fiber explicitly. Formula(15) identifies the consequence of a normalized source for the full correlated shell. These are separate operations. No unpriced count-to-sampler conversion, useful mixing assertion or generic lattice-shell algorithm is used.

Review receipt: author, ROOT and the independent structured-frame reviewer completely read the11276-byte predecessor,SHA256 `0ff3e2f3fccf1a22f9c7987cc75cc3c20fa25f496de2025a3cca1535ce2fa516`. ROOT identified the distinction between the two lattice indices and supplied the exact full-ball inventory proof. ROOT and the independent reviewer then checked the complete literal diff to12830 bytes,SHA256 `5839c3670a2f90b2bea8dfd9a5f81ce24f804431719fae5caba983590aef1738`, correcting that wording and adding the prior-completion credit and inventory proof. Publication changes only status and this receipt. The complete final bytes were read back, frozen dependency pins and local links checked, and the exact manuscript queued for the archive. Frozen sources remain unchanged.
