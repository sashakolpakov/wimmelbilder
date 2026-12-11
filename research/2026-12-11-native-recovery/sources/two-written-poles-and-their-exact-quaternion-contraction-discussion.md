# Two written poles and their exact quaternion contraction

LOCAL symbolic test toward the all-input classical L[1/4,O(1)] target. An acquired all-split pole gives a factor-free matrix realization modulo N. Contracting its quaternion ideal into the quadratic order of a second, mixed-type pole is then an explicit gcd test for eigenline alignment. The calculation is an acquired operation, with a precise success bound for the actual raw planar-pole law. It is not a general limitation on arithmetic decoders of a written pole. No experiments or executable mathematical tests were used.

The inputs come from the all-split-pole section of [the boundary/interior path source](/tmp/boundary-and-interior-projections-of-binary-quaternion-paths-discussion.md) and [Legendre encodings of deep path windows](/tmp/legendre-encodings-and-exact-overlaps-in-deep-quaternion-path-windows-discussion.md), the latter 7538 bytes, SHA256 `d322222b2ae370b4889a92a0682fc4c4e92dcb9fdc419e7fd9b8a62defcf5b50`. ROOT proposed the cross-pole contraction and the planar probability check. The ramified-sector reviewer supplied the distinction between a code and its decoded content, and the exact N-power guard below.

## 1. Acquiring the matrix coordinates from the first pole

Let N be odd. The first written pole is alpha=r+u in the Hurwitz order H, with u pure, Nm(alpha)=N, and `(r,N)=1`; a proper gcd encountered by its source already terminates. Put R=Z/NZ. Since u²=r²-N, the element

    e=(r+u)/(2r) in H/NH

is an explicit idempotent with reduced trace one. At each p dividing N it is neither zero nor one, and is a rank-one idempotent of the split quaternion algebra over F_p. Its lifts remain rank one over Z/p^a. Consequently the left H/NH-module P=(H/NH)e is free of rank two over R.

This assertion has a polynomial-bit construction without prime decomposition. In a fixed integral basis of H, compute the image lattice of right multiplication by e modulo N, represented as `e-image + N Z^4`. Integer HNF/SNF gives generators of its quotient by N Z^4. This quotient is `(Z/N)^2`, so its nontrivial invariant factors are N,N and the SNF transformation gives an R-basis of P. Left multiplication by the quaternion basis on these two generators computes its two-by-two matrices by exact modular lattice arithmetic. The representation

    rho: H/NH -> End_R(P)=M_2(R)

is an isomorphism: locally it is the usual faithful action of the split quaternion algebra on its rank-two column module, and equality follows at every prime power dividing N. No local fields or factors are computed by the algorithm.

One can choose the basis so that rho(e)=diag(1,0). Indeed the images of e and 1-e acting on P are complementary free rank-one R-modules; SNF supplies a generator of each. Freeze this matrix realization before drawing the second pole. Then rho(u)=diag(r,-r).

## 2. The cross-pole ideal is exactly an alignment gcd

Let v be the second pure integral pole, with `Delta=-Nm(v)` a unit modulo N. Its image is traceless:

    V=rho(v)=[[a,b],[c,-a]],       Delta=a²+bc mod N.

Let O_v=Z[v], using its literal basis 1,v, and let O'_v=H intersect Q(v), computed by the fixed-rank lattice intersection; these orders can differ away from N. Compute the actual rank-two lattice

    J=(H alpha) intersect Q(v).

For an integral element x+yv, membership in H alpha is equivalent to membership modulo NH, since NH is contained in H alpha. Modulo N, `H alpha=(H/NH)e`, because alpha=2r e and 2r is a unit. In matrix coordinates this left ideal consists of matrices whose second column is zero. Hence

    x+yv in J  <=>  by=0 and x-ay=0 mod N.

At primes dividing N, O_v is already maximal because its discriminant 4Delta is a unit, so it equals O'_v locally. The literal contraction `J_v=(H alpha) intersect O_v` is the lattice described by these congruences. Away from N the actual contraction is O'_v. Thus J=J_v O'_v; this equality can also be checked by HNF. No identification with a native ramified Picard group is made.

Put `g=gcd(b,N)`, using any integer lift of b. Then the two congruences give the exact basis and index

    J_v=(N, (N/g)(a+v)),
    [O_v:J_v]=N²/g.                                  (1)

This is also obtained directly by HNF. The ideal is supported only at primes dividing N; these are unramified in O_v because 4Delta is a unit there, so J_v is invertible. The actual contraction is therefore `(N,(N/g)(a+v)) O'_v`, also of index N²/g. Formula (1) holds for all odd powers in N. The conjugate first-pole ideal H bar(alpha) gives the same formula with `g'=gcd(c,N)` and generator `-a+v`.

At an inert prime p for the second pole, Delta is a nonsquare. Neither b nor c can vanish modulo p, since otherwise Delta=a². At a split prime, b=0 says precisely that the kernel line of e is a V-eigenline; c=0 says that the image line of e is one. Thus the two contractions detect alignment of a supplied line, rather than all primes at which V admits some eigenline.

There is also a direct coordinate version of the combined test. Taking traces of uv gives `a=-(u dot v)/r mod N`, and therefore

    r²bc = Nm(u cross v) mod N.

Thus `gcd(N,Nm(u cross v))` detects the union of the two alignment supports, without constructing the matrices. The matrix contraction retains their separate orientations. On a mixed-type input this combined gcd cannot equal N, since its value is a unit at every inert prime.

For a squarefree mixed-type input, either a tested g is proper, or g=1 and J_v=(N) is principal. The case g=N is impossible because at least one inert prime is present. In particular this contraction has no hidden productive class remaining on its no-factor branch. This conclusion concerns the specified contraction, not other operations on the two poles.

## 3. Exact probability for the actual raw pole law

In the encoded source the uncorrected second pole is `v=x i+y j`, with x,y uniform modulo N conditioned on x²+y² being a unit. Fix the first pole and the frozen matrix realization. At an odd p dividing N, b is a linear form in x,y and this form is nonzero. Otherwise both rho(i) and rho(j) would preserve the same line. Their commutator would then be triangular with zero diagonal and determinant zero, whereas `[i,j]=2k` is invertible modulo p. The same reasoning applies to c.

The number of admissible pairs (x,y) is `(p-1)^2` when -1 is a square and `p²-1` otherwise. A nonzero linear form vanishes on at most p-1 of these pairs, since the zero pair is inadmissible. Therefore

    Pr[b=0 mod p] <= 1/(p-1),
    Pr[b=0 or c=0 mod p] <= 2/(p-1).                 (2)

These bounds are uniform in the supplied all-split pole. CRT makes the raw local pole laws independent. For balanced N=pq, the probability that either contraction reveals a proper factor from the raw pole is consequently O(1/p+1/q)=O(N^-1/2). A constant-probability conditioning such as the mixed Jacobi-sign sector changes this upper bound only by a constant factor.

For comparison, if the second pole were uniform among all pure residues of unit norm, the single-alignment probability is exactly 1/p. In matrix coordinates there are `p²(p-1)` invertible traceless matrices, of which `p(p-1)` have b=0. Both b=c=0 occur with probability 1/p², so their union has probability `2/p-1/p²`.

The exact deep-middle encoding corrects the raw fair bits only at rare discovered primes. Such a discovered proper prime is already a factor; no decoder is needed on that branch. If there is no such discovery, no pole correction has been made. At the marginal-output level the source's coupling also gives an O(N^-1/4) total-variation correction on balanced semiprimes, so it cannot be omitted when describing the unconditional corrected-pole success probability. Equation (2) is the sharper direct bound for the raw planar law and the unchanged-pole route. It is not a bound on arbitrary use of the correction algorithm's internal records.

## 4. Two nearby algebraic proposals retain the selector problem

For a supplied line spanned by l in R², its V-stable span is already generated by l,Vl because V²=Delta. With l the image line of e, the determinant of these two columns is c. Thus the elementary stable-span/HNF proposal returns exactly the corresponding alignment gcd above. At inert primes every line is cyclic. At split primes a generic supplied line is cyclic as well; producing an eigenline only on the split sector is a different operation.

The formal commutative tensor of the two quadratic algebras modulo N is

    R[s,t]/(s²-r²,t²-Delta) = A_Delta x A_Delta,
    A_Delta=R[t]/(t²-Delta),

using the known idempotents `(1+s/r)/2` and `(1-s/r)/2`. This decomposition is explicitly acquired but leaves the same mixed quadratic algebra on both sides. It is a tensor construction; the actual quaternion poles need not commute. The trace pairing of A_Delta has determinant 4Delta, a unit at all input primes, so its trace-radical test does not distinguish split and inert primes.

Finally, raising the second generator to the written exponent N gives exactly

    v^N = Delta^((N-1)/2) v.

Multiplication or rank tests therefore reduce to the ordinary gcd of N with the known scalar `Delta^((N-1)/2) plus or minus 1`; the norm uses its square times the unit Nm(v), retaining the corresponding valuation truncation when N has powers. For N=pq its scalar modulo p is `chi_p(Delta) Delta^((q-1)/2)`, not chi_p(Delta) alone. Replacing the unknown local Frobenius exponent p by N is not a sector decoder. These gcd computations remain legitimate paid factor tests, but mixed Legendre signs alone do not establish their success rate.

A quadratic norm-zero vector in A_Delta that vanishes at inert primes and is nonzero at a split prime would expose a proper divisor through its coefficients. Neither the known all-split idempotent, the contractions (1), nor the displayed tensor and stable-span constructions supplies that selection. They give explicit operations and invoices for particular proposals, while leaving productive two-pole arithmetic decoding open.
