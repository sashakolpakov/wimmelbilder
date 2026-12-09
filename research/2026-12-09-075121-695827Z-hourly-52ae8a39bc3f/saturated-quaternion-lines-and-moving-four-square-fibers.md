# Saturated quaternion lines and moving four-square fibers

9 December 2026. No arithmetic experiment was used. This gives an exact compact normal form for a quaternionic affine shell, including its entire gluing data and its physical point fibers. It removes an artificial coset inventory. The moving completion marginal remains part of the sampling problem; no count-as-sampler step or generic efficient residue rejection is assumed.

The acquired prerequisites are exact integer linear algebra and rank-exponential Euclidean SVP, as used in [the constrained-shell source](small-modulus-four-square-completions-and-quaternionic-affine-shells.md). That source remains unchanged. Left quaternion multiplication is used throughout. Write H(z,U)=sum z_j conjugate(U_j), identifying Z^r with r/4 integral quaternion blocks. Ordinary integral-coordinate quaternions form the additive lattice Z^4; O_H denotes the Hurwitz additive lattice Z^4 union ((1,1,1,1)/2+Z^4).

## 1. The saturated line has only two possible lattices

Let r>=8 be a multiple of four, T>=0, and U a nonzero integral quaternion vector. Put

    L={z in Z^r:H(z,U)=0},       d=rank L=r-4,

and acquire an exact shortest nonzero w in L. Put m=|w|^2. The real quaternion line W={q w:q in H} lies in the real kernel. Its actual saturated integer lattice is

    J=L intersect W={q w:q in I},                       (1)

where I contains Z^4. Then exactly one of the following holds:

    I=Z^4,                  I=O_H.                      (2)

Indeed, subtract a coordinatewise nearest integral quaternion from any q in I. The remainder delta has every coordinate in [-1/2,1/2], so |delta|^2<=1. If it is nonzero, delta w is a nonzero vector of L; shortestness forces |delta|^2>=1. Equality is possible only when all four coordinates have absolute value1/2. All these remainders represent the same coset modulo Z^4. Thus I/Z^4 has at most that one nonzero coset; if present it is precisely O_H.

The second case is decided by testing whether ((1+i+j+k)/2)w is integral. If it is, the sum of the four coordinates in every block of w is even, and hence m is even. In either case mI is contained in Z^4. An explicit basis of I is known: use 1,i,j,k in the first case, and 1,i,j,(1+i+j+k)/2 in the second.

Because J=L intersect W, it is saturated in L. Smith form therefore extends its explicit four-vector basis to a basis of L. If B consists of the remaining s=d-4=r-8 columns, every z in an affine integer solution set H(z,U)=b has a unique representation

    z=z_a+Bv+q w,       v in Z^s, q in I.               (3)

Here z_a is any integer affine solution, found by Smith form; failure of that linear problem certifies emptiness before any shell operation. The change of coordinates and all rational matrices have polynomial written bit height. There is no list of gluing cosets in (3). At s=0 the prefix is absent.

## 2. The exact moving fiber

Let P be orthogonal projection off W, and set

    p(v)=P(z_a+Bv),       rho(v)=H(z_a+Bv,w),
    F(v)=m(T-|z_a+Bv|^2)+|rho(v)|^2
        =m(T-|p(v)|^2).                                (4)

The coefficients of rho and F are ordinary integers. The quadratic part of F is negative definite at positive prefix rank. With X=mq+rho(v), equation (3) has squared norm T if and only if

    |X|^2=F(v),       X belongs to rho(v)+mI.            (5)

In the integral case this is one residue class modulo m. In the Hurwitz case it is the disjoint union of the two integral classes

    X=rho(v) modm,
    X=rho(v)+(m/2)(1,1,1,1) modm.                      (6)

The physical inverse map is q=(X-rho(v))/m followed by (3). It is exact and injective, including the second class. Thus all shell points are represented once, rather than a witness-dependent subfamily.

If R(v) denotes the cardinality of (5), the exact uniform shell law has

    Pr(v)=R(v)/sum_t R(t),
    Pr(X given v)=1/R(v) on (5).                       (7)

These formulas identify the required marginal; they do not acquire it. An unconditional four-square draw at a chosen v followed by (5) has its actual residue success probability. Repeating only the completion until success does not repair an incorrectly weighted prefix distribution.

The projected lattice Gamma=P(L), with basis PB, has rank s. If V is the Euclidean covolume of L and kappa=[I:Z^4] is 1 or2, then orthogonal volume decomposition gives

    covol Gamma=kappa V/m^2.                            (8)

This is exact rational lattice data (with the covolume represented by its squared value if desired). It does not imply that the moving masks in (5) have constant representation numbers.

## 3. A spacing bound and a fully acquired radius-dependent operation

Every nonzero projected vector has squared length at least m/16:

    lambda1(Gamma)^2>=m/16.                             (9)

For a proof, write z=p+q w with p=Pz nonzero and put a=|p|^2/m. Suppose a<1/16. Subtract an integral quaternion from q, leaving delta_i in [-1/2,1/2]. The resulting nonzero vector of L has normalized squared norm a+sum delta_i^2>=1. Consequently sum delta_i^2>15/16, so every |delta_i|>sqrt(3)/4. Double that vector and subtract the integral quaternion with coordinates sign(delta_i). Its projection is2p, so it remains nonzero, while its normalized squared norm is less than

    1/4+4(1-sqrt(3)/2)^2<1.

This contradicts shortestness. The proof works for either lattice in (2).

The prefix ellipsoid |p(v)|^2<=T has projected real radius at most sqrt(T). Exact shortest-dual branching and Smith form enumerate all its integer prefixes in

    r^(O(r)) (1+sqrt(T/m))^s poly(input bits)            (10)

work. To see the numerical dependence, every inherited sublattice still has minimum length at least sqrt(m)/4. Transference bounds a shortest dual length by4s/sqrt(m); the ball therefore meets O(1+s sqrt(T/m)) levels in that direction. Recurse through at most s dimensions. This is a finite explicit enumeration, including emptiness, not an output-sensitive oracle assumption.

For each enumerated prefix, enumerate q in the translated four-dimensional ball

    |q+rho(v)/m|^2<=T/m,

using the one or two coordinate cosets of I, and test the exact norm. There are O((1+sqrt(T/m))^4) candidates. Listing the resulting physical points and choosing one uniformly yields an exact full-shell sampler in

    r^(O(r)) (1+sqrt(T/m))^(r-4) poly(input bits).        (11)

All weights in this operation are exact finite counts. It is useful only with its displayed radius-to-minimum ratio, or after a separate justified expectation over an acquired input law. In particular, it does not replace that expectation by a worst-case quarter-exponent bound. A supplied shell witness and m>4T certify that the whole shell is a singleton, since the difference of two points would have norm at most2sqrt(T).

## 4. The smaller unsaturated quotient and cheap primitive labels

For comparison, one can already replace the earlier lattice mK+Z^4w by

    Lambda0=K+Z^4w,     K={z in L:H(z,w)=0}.             (12)

The map z maps to H(z,w) modm has kernel exactly Lambda0: if H(z,w)=mq, then z-qw belongs to K. Hence [L:Lambda0]<=m^4. This removes the earlier m^(O(r)) gluing inventory even before saturation. It does not itself eliminate the numerical residue sampler cost. The compact normal form (3) removes the label inventory altogether.

A related finite-label operation is genuinely cheap. Let G=H(L,w) modm, and let rho0+G be the affine gluing-label set. Smith form samples its uniform distribution in polynomial bit work without enumerating its elements. A primitive label means gcd(m,rho_1,...,rho_4)=1. If

    gcd(m, all coordinates of rho0 and of a generator list of G)=1,

then a primitive label exists and a uniform label is primitive with probability at least product_(p|m)(1-1/p)>=1/(1+log_2 m). If that gcd is greater than1, no primitive label exists. At each prime the affine reduction either avoids zero or contains it with frequency at most1/p; the identically zero case is precisely excluded by the gcd test. CRT makes these local events independent. The final Euler-product bound follows by ordering the distinct primes. Thus exact rejection acquires a uniform primitive gluing label at polynomial expected bit cost, with no factorization of m.

For a fixed primitive label rho and a K-prefix, the residual has form

    F(v)=|rho|^2+m[T-|z_c+B_Kv|^2].                     (13)

At every odd prime dividing m the prescribed four-square class is automatically locally feasible: its primitive norm gradient has exactly the required image modulo that prime power. At2 only a constant-depth prefix test remains. If nu=v2(m)>=2, it is T-|z_c+B_Kv|^2 even. If nu=1 and rho has one, two or three odd coordinates, the same test suffices; with four odd coordinates it is T-|z_c+B_Kv|^2=0 mod4. If m is odd there is no2-adic mask restriction. These tests explain why an m-dependent freeze is redundant on this particular primitive-label subfamily.

The label sampler is not a physical shell sampler. Label fibers may have different sizes, may be empty at the requested real radius, and need not cover the nonprimitive part. No uniformity across these fibers is inferred.

## 5. Why choosing the completion first still leaves a terminal

Fixing X determines its gluing residue rho modulo m (or the paired residue in (6)). In a fixed representative of that label, the remaining condition is an exact translated K-shell,

    |Pz_c+B_Kv|^2=T-|X|^2/m.                            (14)

It has no four free completing coordinates. The correct marginal of X is weighted by the number of points on (14); it is not an unrestricted four-square law. Equation (14) is the precise remaining operation if one tries to move the choice of gluing label after a completion draw.

Likewise, a fixed-direction heat bath that conditions on a prefix in (3) is reversible for the uniform shell law only when its actual conditional (5) is sampled and its state-independent choice rule is respected. It preserves that prefix and cannot alone explore every prefix fiber. A witness-dependent smaller family is not a stationary full-shell sampler merely because it contains the witness.

The conclusions here are the acquired normal form, the exact moving-fiber law, the finite-label operation, and the radius-dependent full enumeration (11). A cheap joint contractor for (7) at generic parameters, or a useful coupled update between its fibers, requires an additional proof.

The 10447-byte predecessor, SHA256 `f20042455d31563efa757ff46285acbdf309423242aa76e08c694373a1837591`, received complete author, ROOT and independent primary-source reviews. The sole subsequent clarification states r>=8, its divisibility by four, and T>=0 explicitly. The final 10482-byte review draft has SHA256 `9d2dc4510d9c64d9ef68d1b6817e7a52bc743fc2c2be1d4c3be23920418db591`; ROOT and the independent reviewer checked that exact diff. Publication changes only status and this receipt.
