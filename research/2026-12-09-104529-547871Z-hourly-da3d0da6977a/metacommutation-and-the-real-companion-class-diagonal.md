# Metacommutation and the real companion-class diagonal

9 December 2026. Publication manuscript. This gives exact ideal and graph descriptions of the acquired quaternion companion law. Fixed points of the operand-ideal permutation are neither necessary nor sufficient for real marked-complement equality. The graph description retains the actual equality as an inversion-diagonal statistic. A literal fixed-point sublaw and a broader supplied-eigenvalue sublaw are acquired without factoring. Neither supplies a useful class-return probability. No arithmetic experiment was used.

Use the right Hurwitz order O and h(v,w)=sum conjugate(v_i)w_i, with odd N>1. The law, real eta mark and fixed-rank comparison algorithm are those of [Real complement comparisons for quaternion companions](real-complement-comparisons-for-quaternion-companions.md),13709 bytes,SHA256 `72867df278ff6416c3ee8c7d039477aec93c20275f95b7b7709248efccc53011`. Put H_N=N^3 product_(p|N)(1-p^(-2)). The uniform primitive C=(v,w), C* C=N I_2, has1152H_N points, with24 companions per first column. The count is not evaluated from unfactored N.

## 1. The exact operand-ideal permutation

Write v=(a,b), A=|a|^2, B=|b|^2, A+B=N. Primitivity and N>1 imply A,B>0. If gcd(A,B)>1, it already gives a proper factor of N. On the remaining branch gcd(A,B)=1. Conversely this condition makes v order-primitive, because conjugate(a)O+conjugate(b)O contains AO+BO=O.

The right ideal I=conjugate(a)O intersect conjugate(b)O has norm AB, by coprimality and the product of the two indices. Any generator x of I gives

    c=a x/A, d=-b x/B.                                 (1)

These are integral, have norms B,A, and satisfy h(v,(c,d))=0. Conversely every companion gives the generator x=conjugate(a)c=-conjugate(b)d of norm AB. Uniform right unit multiplication gives exactly the24 companions. HNF acquires I and the Hurwitz Euclidean algorithm acquires a generator, in polynomial bit work without factoring A or B.

There is also the labeled-ideal identity

    cO=BO+a conjugate(b)O.                              (2)

Orthogonality implies A c=-a conjugate(b)d. Since A is a unit modulo B and BO is contained in cO, this gives containment in the right side of(2). Left multiplication by a is invertible modulo BO, so both sides have index B^2. This proves equality. For fixed a it is the permutation of norm-B right ideals induced by left multiplication by a modulo B. Conjugating handedness gives ordinary metacommutation. Conditional on fixed coprime A,B, the actual first-column law is the product of the two uniform norm shells, followed by(1) and its uniform unit. The operation swaps, but does not otherwise refresh, {A,B}.

For a supplied odd prime B=p, this ideal permutation fixes p+1 labels if a is scalar modulo p, and otherwise fixes

    1+Legendre(Tr(a)^2-4A,p)
      =1+Legendre(Tr(a)^2-4N,p).                       (3)

This is the projective action of an invertible two-by-two matrix. [Cohn--Kumar](https://arxiv.org/pdf/1307.0443),Theorem1.1 and Section3, analyze the prime metacommutation action. [Forsyth--Gurev--Shrima](https://arxiv.org/pdf/1503.06259),Theorem4.1, identify it with the projective-line action, including a general quaternion of norm prime to p. [Leite--Machiavelo](https://arxiv.org/pdf/2504.08709),Theorems1--2, state the discriminant in(3) and determine nontrivial cycle lengths by a polynomial over the supplied prime field. These statements count ideal labels, not the real rank-seven sections below. Formula(3) is a local quadratic-character statistic at the operand modulus.

## 2. Fixed ideal labels and real class matches differ

Here ideal fixedness means cO=conjugate(b)O. Let

    b=1+3i, a=s+10t j,
    c=1-3i, d=-s-8t j+6t k,                            (4)

with s odd,5 not dividing s, and t>=1. Then A=s^2+100t^2 is coprime to B=10. The identity b j conjugate(b)=-8j+6k gives d=-conjugate(b)^(-1)conjugate(a)conjugate(b), so C* C=(A+10)I_2. The ideal is fixed because c=conjugate(b).

Nevertheless the norm-one Hurwitz units perpendicular to a are exactly +/-i,+/-k, whereas those perpendicular to d are exactly +/-i. No half-integral unit is perpendicular to either: its signed-coordinate sum has odd s and otherwise even terms. Conjugation gives equal such counts for b,c. A norm-one vector of O^2 occupies one block, so r_1(K_v)-r_1(K_w)=2. The real complements are not isometric, even before retaining eta.

For the converse distinction take a=i,b=1+t j with odd t>=3, and w=(b,i). Then h((i,b),(b,i))=0, with N=t^2+2. The ambient block swap gives a marked real match with global sign+. Yet bO differs from conjugate(b)O: equality would require conjugate(b)^2/(1+t^2) in O, while its scalar coordinate is -1+2/(1+t^2) and its i,k coordinates vanish. It is not Hurwitz-integral. Thus neither predicate contains the other. These are symbolic distinctions, not probability estimates.

## 3. The full real comparison as a finite inversion diagonal

Put T_N={g in O/NO:|g|^2=-1 modulo N}; it has H_N elements. In the rational quaternion plane with Hermitian metric N times the standard metric, define

    Lambda_g={(u/N,v/N):u,v in O, v=g u modulo NO}.     (5)

The anti-isometry condition makes this an integral unimodular O-lattice containing the labeled norm-N axes e_1,e_2. Both axes are order-primitive, since their pairings with Lambda_g range over O. Conversely every primitive N I_2 frame gives one such graph. Standardization and one of1152 uniform ambient automorphisms give the exact primitive frame law. The split chart O/NO=M_2(Z/N) and uniform determinant-minus-one matrices are acquired by [the odd full-frame source](full-two-row-hurwitz-frames-with-odd-determinant.md),Sections1 and3, without factoring N.

Let kappa(g) be the marked real class of the e_1-complement in Lambda_g: it is the section Re(u)=0 of(5), with its canonical eta. Coordinate swap maps Lambda_g isometrically to Lambda_(g^(-1)), and carries the e_2-complement to its first complement with the mark. Hence the actual companion-match probability is exactly

    rho_N=H_N^(-1) sum_(g in T_N)
                   1_{kappa(g)=kappa(g^(-1))}.         (6)

Every summand is computable by fixed-rank arithmetic. This does not contract the H_N-sized inventory. The section-isometry predicate in(6) is precisely the information missing from(3); no trace formula for the ideal permutation alone evaluates it.

## 4. Literal fixed points and supplied split eigenvalues

Cayley--Hamilton gives g^2-Tr(g)g-1=0 on T_N. Since g is invertible,

    g=g^(-1) if and only if Tr(g)=0.                    (7)

These are split involutions in the matrix chart. Modulo p^e their count is |GL_2(Z/p^e)|/phi(p^e)^2=p^(2e-1)(p+1), the number of ordered complementary rank-one summands. Thus their exact fraction in T_N is1/phi(N). This count does not evaluate an unfactored phi value.

Their normalized law is acquired directly. Draw a uniform primitive column u modulo N by a gcd test, with acceptance at least1/zeta(2). Use Bezout and one uniform parameter modulo N to draw a uniform row v satisfying vu=1. Put P=uv and g=2P-I. Each rank-one projector has exactly phi(N) such presentations. Therefore g is exactly uniform on the literal fixed set, in expected polynomial bit work. Its graph has the actual ambient coordinate-swap isometry, giving global sign+. The earlier small ambient-match bound for the UNBIASED frame law cannot be applied to this law supported on ambient matches.

There is a wider paid family. Supply r modulo N with both r and r^2+1 units, put s=-r^(-1), and draw the same uniform projector P. Then

    g=s I+(r-s)P                                      (8)

is uniform among determinant-minus-one matrices of trace r+s. The eigenvalues r,s are distinct at every prime, so every such matrix has the unique projector P=(g-sI)/(r-s); there are no omitted nonsplit local strata for this supplied trace. Moreover

    -g^(-1)=sP+r(I-P).

The sign change on the second quaternion coordinate identifies kappa(-g) with kappa(g). Thus this biased class-return test compares kappa(g(P)) with kappa(g(I-P)). It is an acquired normalized trace slice without a rare rejection or unknown eigenvalue label. For r=+/-1 it reduces to the synchronized fixed-point family. For other supplied r no useful return probability or mixed-sign rate has been established.

The finite identities retain all relevant labels and exact normalizations. They leave the missing probability as a specific arithmetic correlation of two marked real sections. Uniform sampling, a local fixed-ideal trace, and an always-matching ambient subfamily are distinct operations; none by itself proves a quarter-exponent factoring algorithm.

Review receipt: author, ROOT and the independent dyadic reviewer read the complete9008-byte draft, SHA256041533b59059fe9f77dc31511a5ddf0082273081e125f18c1f02969d06da696b. ROOT and the independent reader reopened all three cited primary papers. The structured-frame reviewer separately checked the ideal identity, symbolic families, graph law and projector sampler, and supplied the fixed-eigenvalue extension. Publication changes only the status and this receipt. The complete final bytes were read back and all local links checked; frozen sources remain unchanged.
