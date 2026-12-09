# Paired quaternion-frame compilers and synchronized real discriminant signs

9 December 2026. Publication manuscript. Two acquired primitive physical quaternion frames may be connected through an arbitrary real orthogonal rewiring whose denominator is coprime to N. If the induced rational comparison carries the real complement integrally, its discriminant action has the SAME sign at every prime power dividing N. The rewiring need not preserve any complex structure and may depend on both frames. This is a precise scope result for the displayed paired-frame construction, not a restriction on general real complement isometries. No arithmetic experiment was used.

The physical frame and discriminant conventions are those of [Real complement comparisons for physical quaternion companions](real-complement-comparisons-for-physical-quaternion-companions.md),9568 bytes,SHA256 `e1ff393fcb38582cbfb25b05c6f5bd918b49d83225bbe46f322ec0a5fc5be6c2`. The different [complex-structure transport lemma](integral-real-complement-transport-preserving-a-complex-structure.md),5417 bytes,SHA256 `c48b04126f56436a9a83f23f2439a2e6f2ecf054357d6b1c754f00f18a7192e7`, requires an integral intertwiner but permits arbitrary denominators. Neither frozen source is modified.

## 1. The exact paired construction

Let N>1 be odd. For j=1,2 supply a primitive physical quaternion frame C_j in O_L^(2 by2), with C_j* C_j=N I_2 and order-primitive first column. Let A_j be its real8-by8 matrix on two quaternion coordinates, in the standard basis(1,i,j,k) of each block. Thus

    A_j^t A_j=A_j A_j^t=N I_8.                         (1)

Let e_1 denote the real unit in the first quaternion block. Supply a rational real orthogonal S with a written common denominator D satisfying gcd(D,N)=1. Assume

    v=A_2 e_1, w=A_1 S e_1

are physical primitive integer vectors. The first condition on v is automatic; physicality and scalar primitivity of w are exact finite tests. The usual choice S e_1=e_5 gives the second column of the first frame. Put

    T=A_1 S A_2^t/N.                                  (2)

It is a rational real orthogonal map and Tv=w. All these operations and denominator checks have polynomial bit cost in the written data. The two frames may be equal or different; no independence assumption is made.

Suppose that T carries K_v=v^perp intersect Z^8 integrally into K_w. Both lattices have determinant N, so this is an integral isometry onto K_w. Let r modulo N be its multiplier on the canonical cyclic discriminant generators. Then r^2=1 modulo N. We prove the exact conclusion

    r=det(S) modulo N.                                (3)

Since det(S) is the single rational sign+1 or-1, no proper factor is obtained from a mixed discriminant sign in this construction.

## 2. Half-dimensional quaternionic kernels

Fix an odd p dividing N, for proof only, and reduce all p-integral matrices modulo p. Equation(1) shows that the image of A_j is a totally isotropic subspace of the nondegenerate standard eight-dimensional quadratic space. Its dimension is at most four.

Order primitivity of the first quaternion column v_j supplies t_j in O^2 with h(v_j,t_j)=1. The map q to v_j q is injective modulo p: if v_j q=0, conjugating its two coordinates gives conjugate(q) conjugate(v_(j,i))=0, and multiplying by the coordinates of t_j and summing gives conjugate(q)=0. Thus the image of A_j already contains a four-dimensional quaternion line. Therefore

    rank(A_j mod p)=4,
    K_j=ker(A_j mod p)=im(A_j^t mod p)                 (4)

is a maximal totally isotropic four-plane. The second equality follows from A_j A_j^t=0 and the dimensions.

Each K_j is stable under simultaneous right multiplication by O/pO, since A_j is quaternion-linear. At odd p the split algebra O/pO is M_2(F_p). The intersection K_1 intersect K_2 is also a right M_2(F_p)-module, and hence has EVEN F_p-dimension. An elementary proof uses the matrix units: W=W e_11 direct-sum W e_22, and multiplication by e_12,e_21 gives inverse linear identifications of the two summands. In particular

    4-dim(K_1 intersect K_2) is even.                  (5)

This is the compatibility supplied by the quaternion frames. It is not assumed for arbitrary real orthogonal similitudes.

## 3. The elementary orthogonal parity calculation

In a split quadratic space of dimension2d over a field of odd characteristic, let K be a maximal isotropic d-plane. For any orthogonal R,

    det(R)=(-1)^(d-dim(K intersect RK)).                (6)

To verify(6), use a hyperbolic basis with K spanned by e_1,...,e_d. The stabilizer of K has block matrices with diagonal blocks B and B^(-t), so every stabilizer element has determinant one. If j=d-dim(K intersect RK), choose a basis of the common intersection and complete the two isotropic planes by dual vectors. Their noncommon parts form j hyperbolic pairs. Thus a stabilizer change of hyperbolic basis makes RK the span of e_1,...,e_(d-j),f_(d-j+1),...,f_d. Swapping exactly those j pairs sends K to that plane and has determinant(-1)^j. Any other such map differs by a stabilizer element. This proves(6), including j=0.

By(5),(6), an orthogonal map carrying K_2 to K_1 can be chosen with determinant+1. Apply(6) after such a change of basis. For arbitrary orthogonal S modulo p,

    (-1)^(4-dim(K_1 intersect S K_2))=det(S).           (7)

The denominator hypothesis makes the reduction of S a genuine invertible orthogonal matrix at every p dividing N. Using(4),

    rank(A_1 S A_2^t mod p)
            =4-dim(K_1 intersect S K_2).              (8)

Indeed A_2^t maps onto K_2, S takes this onto S K_2, and A_1 has kernel K_1. Equations(7)--(8) say that the rank in(8) is even or odd according to the ONE global determinant sign of S.

## 4. Integral complement transport permits only rank zero or one

Choose integer z_v,z_w with v dot z_v=w dot z_w=1. Write gamma_v=[z_v-v/N] and gamma_w=[z_w-w/N]. The discriminant multiplier means that, for some k in K_w,

    T(z_v-v/N)=r(z_w-w/N)+k.

Consequently

    Tz_v=r z_w+k+(1-r)w/N.                            (9)

Every integer x decomposes as (v dot x)z_v plus an element of K_v. Its latter image is integral, so(9) gives the ACTUAL matrix congruence

    N T=(1-r)w v^t modulo N.                          (10)

In particular N T is integer; this also follows directly by applying T to Nx-(v dot x)v. Since both v and w are primitive, their reductions are nonzero at every p dividing N. At each odd prime power p^a exactly dividing N, r^2=1 implies r=+1 or-1 modulo p^a. Thus(10) has rank zero modulo p in the first case and rank one in the second. There is no ambiguity from higher valuations: +1 and-1 remain distinct modulo p.

But N T=A_1 S A_2^t. Comparison with(7)--(8) forces r=+1 at EVERY prime power when det S=+1, and r=-1 at EVERY prime power when det S=-1. CRT proves(3). This is a proof using local fields; the algorithm need not factor N or construct any split chart.

For r=+1, T itself extends integrally to the ambient Z^8 and is a signed permutation. For r=-1, changing only its action on the normal line, namely T_minus=T-2w v^t/N, gives the integral ambient extension sending v to-w and agreeing with T on K_v. These are the standard discriminant-glue conclusions from the cited physical comparison source. They do not say that T itself is integral in the negative case.

## 5. Exact remaining scope

The theorem covers any written S satisfying the unit-denominator hypothesis, including a frame-dependent, non-quaternion-linear real rotation. Finite small-modulus coordinate selection of the input frames does not alter this algebraic conclusion. It also covers comparisons between two DIFFERENT primitive quaternion frames, because their local kernels have the even-intersection property(5).

It does not cover an internal S with genuinely N-supported denominators, arbitrary real similitudes whose local kernels lie in different orthogonal components, or an unrelated real complement isometry. A complete real comparison test must retain those cases. No supplier for such a useful component-changing transport, and no class-return probability for it, is asserted here.

Review receipt: author, ROOT and the independent primary-supplier reviewer completely read and passed all8310 bytes of the draft,SHA256 `d8f1ffc216bd5f9343c7c1412212c5e702155d516decb664dee8ce68d98c4b99`. Publication changes only status and this receipt. The complete final source was read back, frozen dependency pins and relative links checked, and the exact bytes queued for the archive. No earlier source was changed.
