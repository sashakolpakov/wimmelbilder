# Integral real-complement transport preserving a complex structure

9 December 2026. Publication manuscript. For an order-primitive physical quaternion vector of odd norm, a real linear map intertwining one standard quaternionic complex structure with an integral unimodular complex structure cannot transport its real complement integrally without transporting the entire integer lattice integrally. In the orthogonal case it is an ambient signed permutation and gives only a global discriminant sign. This covers nonlocal quaternion-linear maps with arbitrary denominators. General real complement isometries remain outside the hypothesis. No arithmetic experiment was used.

Use the physical conventions of [Real complement comparisons for physical quaternion companions](real-complement-comparisons-for-physical-quaternion-companions.md),9568 bytes,SHA256 `e1ff393fcb38582cbfb25b05c6f5bd918b49d83225bbe46f322ec0a5fc5be6c2`. The distinct [block-supported transport criterion](rank-changing-physical-block-updates-and-real-complements.md),10466 bytes,SHA256 `2741abed3d9fb614de2678cdf5ad498387497a9958f59801e72c83315e79bf3d`, uses unchanged-coordinate content instead. Neither frozen source is modified.

## 1. An explicit physical Hermitian Bezout vector

Let O be the Hurwitz order, O_L its integer-coordinate suborder, and v in O_L^r with odd positive norm N. Put h(v,x)=sum conjugate(v_i)x_i and assume order primitivity

    h(v,O^r)=O.                                        (1)

An integer normal form in a fixed Hurwitz basis produces t in O^r with h(v,t)=1. Since2O is contained in O_L, the vector2t is physical. Choose integers a,b with2a+Nb=1 and set

    z=2a t+bv in O_L^r, h(v,z)=1.                     (2)

All operations have polynomial bit cost in the written vector and dimension; the normal form supplies an actual solution, not a factorization of N or a search over shell points. In particular v is scalar-primitive in L=Z^(4r), because v dot z=Re h(v,z)=1.

Let J be simultaneous right multiplication by i. It is an integral orthogonal complex structure: J^2=-I and J^(-1)=-J. Right linearity of h gives

    v dot Jz=Re h(v,zi)=Re i=0,
    Jz in K_v={x in L:v dot x=0}.                      (3)

For every x in L the scalar v dot x is an integer and

    x=(v dot x)z+[x-(v dot x)z],
    x-(v dot x)z in K_v.                               (4)

Thus L is generated additively by K_v and this explicitly acquired z.

## 2. One integral complex structure is enough

Let T be ANY real linear map on R^(4r). Suppose

    T(K_v) is contained in L,
    T J=J' T, with J' in GL_(4r)(Z).                   (5)

For the intended application J' is an integral complex structure, so J'^2=-I; the argument only needs its integral inverse. By(3),(5),

    J' Tz=T(Jz) in L,
    Tz=J'^(-1)T(Jz) in L.                             (6)

Equation(4) now proves T(L) is contained in L. No orthogonality, a priori rationality, or denominator bound on T was needed for this integrality conclusion.

If T is orthogonal, its integral matrix is necessarily a signed permutation, so T(L)=L. If it also sends v to a physical vector w, then N=|w|^2 and its restriction is an ambient extension of the real complement comparison K_v to K_w. On their cyclic discriminant groups the induced multiplier is the global plus sign. Indeed, with the canonical class gamma_v=[z-v/N], its image is[Tz-w/N], the canonical generator gamma_w. If Tv=-w instead, the multiplier is the global minus sign. A non-global square root of one modulo N is therefore impossible under(5).

A rational quaternion-linear map satisfies T(xi)=T(x)i, hence(5) with J'=J. The same conclusion holds for any explicitly supplied semilinear map satisfying T(xi)=T(x)u when right multiplication by u is an integral unimodular map; for example u is one of+/-i,+/-j,+/-k. More generally one may test the matrix identity in(5) directly. No statement is made about a semilinear convention whose target complex structure is not integral.

## 3. Exact scope for acquired transports

Quaternion-preserving integralization and known-frame alignment may produce rational maps with genuine N-supported denominators. This lemma does not deny those operations. It says that if such a map also carries the physical REAL hyperplane lattice K_v integrally, its quaternion-linearity already forces an integral ambient extension. Enlarging its support beyond a two-row block or allowing larger denominators does not avoid this conclusion.

Given a complete real lattice isometry f:K_v to K_w, its rational orthogonal extension obtained by specifying v to w can fail(5). Those comparisons are not excluded. Nor does the lemma prove that every integral complement comparison respects any quaternionic or integral complex structure. The acquired full comparison test must retain these genuinely real possibilities; restricting it to quaternion-preserving transports would discard every possible mixed discriminant sign on the stated primitive odd input.

Review receipt: author, ROOT and the independent primary-supplier reviewer completely read and passed the5200-byte draft,SHA256 `837d70acd53268b989f5075266ac9e31e0b46e4d14e8992009c0b5b40871a17d`. Publication changes only status and this receipt. The final bytes were fully read back, the two frozen dependency pins and relative links checked, and the exact source queued for the archive. No earlier manuscript was changed.
