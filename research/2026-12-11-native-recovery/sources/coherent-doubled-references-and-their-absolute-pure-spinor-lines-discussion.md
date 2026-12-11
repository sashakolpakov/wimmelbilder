# Coherent doubled references and their absolute pure-spinor lines

LOCAL static continuation of the [free hyperbolic eight-block construction](/tmp/a-free-hyperbolic-eight-block-from-a-native-ternary-seed-discussion.md). Two such references at the SAME native label have a principal relative pure-spinor line over R=O[1/2]. More strongly, each has an explicit primitive generator in the fixed rational octonion half-spin module of the standard form I8. Thus this coherent doubling introduces no new native two-torsion reference class. This statement concerns the prescribed reference construction, not arbitrary rational maximal isotropic planes or arbitrary orthogonal changes of an input lattice.

Put O=Z[theta], theta^2=-n, with n=2N or34N as in the eight-block source. All identities below hold over R itself, including its odd nonmaximal localizations. Identify the standard I4 with Hamilton quaternions H_R in the oriented basis 1,i,j,k. Write quaternion conjugation with a bar; its norm and symmetric bilinear form are q and B. The seed construction supplies null vectors z,b in H_R with B(z,b)=1. Its operators are

    p=I-z b^t-b z^t,
    T_ij=sum_(k,l) epsilon_ijkl z_k b_l,
    P=Rz direct-sum im((p+T)/2),
    Q=Rb direct-sum im((p-T)/2).

They give complementary projective isotropic planes P,Q in I4. The actual free Lagrangian of the doubled eight-block is P in the first copy direct-sum Q in the second copy. The Bezout cancellation in the earlier source chooses a free basis of this module; it does not change the module.

## 1. Coherence and the relative cancellation

For the fixed orientation, the elementary Hodge identities give star(z wedge u)=z wedge u when Tu=u, and star(b wedge v)=b wedge v when Tv=-v. Thus P and Q always belong to the same fixed ruling, for every seed and every allowed choice of b. This includes comparison of two independently supplied seeds at the same n.

Relative to any one projective polarization H(P0)=P0 direct-sum Q0, the relevant rank-two half-spin bundle for I4 is R direct-sum det(P0). The corresponding bundle for the opposite polarization is R direct-sum det(Q0). Their canonical scalar evaluation is perfect. The pure lines attached to another seed's OWN complementary pair P,Q pair to a unit. In local hyperbolic coordinates, the chart

    P=span(e1+t f2,e2-t f1),
    Q=span(f1+s e2,f2-s e1)

has pure vectors (t,1) and (s,1) in the two polarizations. Their evaluation is 1+ts, whereas the cross-plane pairing determinant is (1+ts)^2. Since P and Q are complementary, this evaluation is a unit. The other projective charts give the same criterion. This argument is local over R and then descends; its unit assertion uses only each seed's own pair. It does NOT assume that planes taken from different seeds are complementary.

Consequently the tensor of the two pure lines, which is the doubled relative pure line, maps isomorphically to R. Changing the free Bezout basis is a GL4(R) change and cannot alter this ideal class. The next section supplies an absolute generator and removes any possible unknown fixed reference class from this relative argument.

## 2. A literal quaternion idempotent fixes the absolute normalization

Define

    f=b bar(z)/2,             e=bar(f)=z bar(b)/2.

Their traces are one and their norms are zero. Therefore e and f are complementary idempotents: e+f=1, ef=fe=0. All their entries belong to R. Standard Hamilton multiplication, with the orientation already used to define T, gives the exact operator identities

    Left(f)=b z^t+(p-T)/2,
    Left(e)=z b^t+(p+T)/2.                           (1)

For example these follow by expanding the skew part of Left(b bar(z)):

    T=I-z b^t+b z^t-Left(b bar(z)).

Thus P=ker Left(f) and Q=ker Left(e), literally as projective modules, not just as vector spaces over K. This also verifies the ruling sign without choosing an unknown local square root.

Apply the fixed integral isometry g that conjugates BOTH Hamilton coordinates of H_R direct-sum H_R. It fixes each scalar coordinate and negates the six imaginary coordinates. Quaternion conjugation reverses products, so

    g(P direct-sum Q)
        =ker Right(e) direct-sum ker Right(bar(e)).   (2)

There is no seed-dependent transport or principalization in g.

## 3. The fixed rational octonion Clifford module

Use the Cayley--Dickson algebra C=H direct-sum H over Q, with multiplication

    (a,b)(c,d)=(ac-bar(d)b, d a+b bar(c)).            (3)

Its norm is the standard I8. For v in C define a sixteen-dimensional Clifford matrix on C direct-sum C by

    Gamma(v)=[[0,Left(v)],[Left(bar(v)),0]].         (4)

The composition identity and polarization give Gamma(v)^2=q(v)I and the Clifford anticommutation relations. The matrices for the eight standard unit vectors have integral signed-permutation blocks. Take the second C summand as the fixed rational half-spin module Splus; the even Clifford algebra preserves it. In particular Gamma(1)Gamma(e_i) acts there by the usual octonion Left(e_i), so this is the standard rational eight-dimensional model, not a projective module chosen from the seed.

The products of distinct standard Clifford matrices are trace-orthogonal with squared matrix norm16. Consequently, after inverting two, they give the full matrix algebra, and the even products give the two split half-spin matrix blocks. This is also a direct fixed-size verification of the integral module normalization; it needs no Skolem--Noether intertwiner ideal over O.

Put s=(e,0) in C_R=Splus tensor R. From (3),

    (a,b)s=(a e,b bar(e)).                           (5)

Equations (2) and (5) show that the Clifford annihilator of s is exactly g(P direct-sum Q). Its quaternion trace is one. Hence s is primitive over R: if a scalar t in K makes every coordinate of ts belong to R, then t=trace(te) belongs to R. The entire integral pure line in this fixed module is therefore R s, including at every odd conductor prime.

The six coordinate sign changes in g have a fixed Clifford lift U: multiply the matrices in (4) for indices 1,2,3,5,6,7 in the ordered basis (1,i,j,k,l,il,jl,kl). The product is even, preserves Splus, and its restriction and inverse are integral signed-permutation matrices. Clifford equivariance gives

    s_ref=U^(-1)s,
    Ann(s_ref)=P direct-sum Q.                       (6)

Thus s_ref is an explicit primitive generator of the ABSOLUTE pure line of the coherent doubled reference in the standard rational half-spin lattice. The sign of the lift is immaterial; its scalar is a known unit.

## 4. Actual exterior-reference transport and scope

The eight-block source supplies dual free bases l_i,m_i with B(l_i,m_j)=delta_ij. Starting from s_ref, the even products of the four creation operators Gamma(m_i) give eight columns of Splus over R; their normalizing powers of two are units in R. The Clifford relations with the Gamma(l_i) give the inverse coefficient extraction. Hence this is an acquired GL8(R) identification of the exterior half-spin reference with the fixed rational module. Its heights are polynomial: all matrices have fixed size and the seed, Bezout, and eight-block columns already have polynomial written height. No unknown ideal-class trivialization is being delegated to an abstract matrix-algebra theorem.

For two references, compose these two written GL8(R) identifications. Their absolute pure lines are individually principal over R, not merely squares of principal ideals. On returning to O, the only possible comparison support is the known dyadic prime; the construction inverts no17 or unknown prime. If an application separately changes labels or introduces a helper transport, that operation requires its own ledger and is not covered by the same-label statement here.

The proof does not assert that general rational orthogonal gauge changes preserve an arbitrary integral pure-line ideal. It establishes the specific reference normalization needed for that further audit. It also gives no productive native two-torsion output from varying these coherent seeds: every such reference has the explicit generator (6). No experiments, executable mathematical tests, archive edits, or Git operations were used.
