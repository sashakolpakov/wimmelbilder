# Rational orthogonal gauge changes and corrected native spinor halves

LOCAL static corollary to the [compact pure-spinor contractor](/tmp/compact-pure-spinor-line-ideals-from-a-good-native-graph-discussion.md) and the [literal half of its real-lattice correction](/tmp/halving-the-known-support-correction-between-real-unimodular-eigenlattices-discussion.md). Two acquired rational orthonormalizations of the SAME native real lattice give the same corrected half modulo the known ramified helper classes. The proof preserves the actual determinant volume and uses a Clifford-unit guard at every unknown input prime. It does not assume a literal square root is unique at a nonmaximal conductor place.

Put O=Z[theta], theta^2=-n, n=2N or34N, with N odd and prime to34. Allow arbitrary powers in N. Supply a positive integral unimodular real lattice M of rank r=2k divisible by8, its projective O-action T, and TWO acquired rational orthonormalizations B_i. Use one orientation of M, and change one standard basis sign if needed so both B_i preserve it. Each denominator discrepancy is required to be a unit at N. A proper gcd is a factor exit; a full gcd N is not declared to satisfy this hypothesis. Both runs use the same native label and one fixed doubled free hyperbolic reference over O[1/2].

All original module determinants are measured in a single supplied K-volume. The two compact runs, with their actual graph transports and scalar cochains, return

    J_i^2=(alpha_i) D F_i,                           (1)

where D is the same determinant ideal of M, and F_i is the literal comparison ideal, not a freely changed class representative. Write the helper extraction of the correction-half source as

    R_i=R2^(e_2i) R17^(e_17i),
    rho_i=sqrt(Nm(F_i/R_i))>0,
    G_i=F_i/[(rho_i)R_i],    A_i=G_i intersection O,
    H_i=J_i A_i^(-1).                                (2)

Here R2=(2,theta), the R17=(17,theta) factor occurs only in the34N branch, and the helper exponents are in{0,1}. These are all written ideals and exact rational scalars already acquired by the two contractors. In particular A_i/bar(A_i)=G_i. The claim is that H_2/H_1 is principal times a product of the known R2,R17 classes. Its principal generator and helper label can then be acquired in polynomial written work.

## 1. A rational lift which is a unit at every native prime

In common standard coordinates let

    g=B_2^(-1)B_1 in SO_r(Q).                         (3)

At every p dividing N, g belongs to SO_r(Z_p), because both changes of lattice are integral isomorphisms there. A rational GSpin lift exists: the exact field sequence is Q* -> GSpin -> SO ->1; see Casselman, Theorem3.12, [primary notes, page12](https://personal.math.ubc.ca/~cass/research/pdf/Clifford.pdf#page=12). The following additional unit assertion has an elementary local proof.

For an integral isometry of I_r over Z_p, with p odd, fix a standard unit vector e. The two quantities q(ge-e), q(ge+e) sum to4. At least one is a unit. In the minus case reflection in ge-e sends ge to e. In the plus case reflection in ge+e sends ge to -e, followed by reflection in e. These reflections have unit norm and are integral. Recurse in the fixed vector's unimodular perpendicular. The total number of reflections is even when the original determinant is1. Their Clifford product is therefore an integral even Clifford unit lifting g. This uses no local square-root or factorization algorithm.

Choose any rational lift U_0. At each p dividing N it differs from such a local unit lift by a scalar c_p in Q_p*. This follows from the scalar kernel of GSpin -> SO, not from a chosen spin representation. A single rational scalar can cancel the finitely many valuations v_p(c_p). After rescaling U_0 by that scalar, obtain a rational lift U with

    U and U^(-1) integral Clifford operators at every p|N,
    a=nu(U) in Q_(>0),   v_p(a)=0 for p|N.           (4)

Positivity follows because the rational form is positive definite: a reflection-product multiplier is a product of positive rational norms, and rescaling multiplies it by a rational square. The simultaneous rescaling is used only for existence in this proof. It does not presume that the prime factors of N or the scalar are acquired.

The common free hyperbolic reference is integral over O_p at each p|N. Its exterior Fock lattice is thus preserved by every integral Clifford unit in (4), including when O_p is nonmaximal. The graph unipotents in the compact algorithm also have integral unit spin lifts at these places: their exterior coefficients are integral sub-Pfaffians. A common component switch can be applied to both runs. Since g has determinant1, the two eigenplanes have the same component; no independent change of chirality is made.

Normalize the conceptual spinors psi_i by the empty coordinate1 in each good graph and carry their unit graph transports back to the SAME Fock module. They are primitive over every O_p, p|N. Consequently there is a scalar s in K* with

    U psi_1=s psi_2,          s in O_p* for p|N.      (5)

Primitivity here is a module assertion: each psi_i has a coordinate or a coordinate-linear functional equal to a unit. Applying U and its inverse gives both s and s^(-1) in O_p. Merely knowing v_p Nm(s)=0 would not suffice at a nonmaximal order.

## 2. The Cartan multiplier and the exact ideal ratio

Use the Cartan quadratic map Phi from a pure spinor line to its maximal-isotropic determinant line. Its square-line normalization is the one in equation(2.25) of Balogh--Harnad--Hurtubise, [primary paper](https://arxiv.org/pdf/2007.03586). Its GSpin equivariance in these conventions is

    Phi(U psi)=a (wedge^k g) Phi(psi).                (6)

The multiplier is a ONCE. Spin equivariance and the central scalar action determine it: a scalar c acts on psi by c, on the quadratic Phi by c^2, and has Clifford multiplier c^2. Thus no dimension-dependent power a^(k/2) occurs.

For clarity, hold the rational eigenvolume vectors w_i transported from the SAME original K-volume, so wedge^k g sends w_1 to w_2. Write Phi(psi_i)=lambda_i w_i. The compact ideal identity is lambda_i J_i^2=D F_i, hence alpha_i=lambda_i^(-1). Equations(5)-(6) give

    s^2 lambda_2=a lambda_1,
    alpha_2/alpha_1=s^2/a.                          (7)

Define the proof ideal

    P=J_2 / [(s)J_1].                               (8)

The two normalized line ideals J_i and the scalar s are units at every p|N. Thus P=O there. Dividing the two identities(1), with their literal scalar convention(7), yields

    F_2/F_1=(a)P^2.                                 (9)

All identities are invariant under a fixed identification of the common Fock module with a rational spin module. Such an identification need not have principal line discrepancy for this comparison: its fixed factor cancels. Alternatively, the [absolute doubled-reference source](/tmp/coherent-doubled-references-and-their-absolute-pure-spinor-lines-discussion.md) supplies a primitive absolute vacuum over O[1/2]. Direct sums of eight-blocks give the requisite tensor-product integral property. Neither option requires writing an exponentially large spin matrix at growing rank.

Taking rational ideal norms in(9) shows that the helper parities in(2) agree, so R_2=R_1. Since a>0,

    rho_2/rho_1=a Nm(P),
    G_2/G_1=P^2/(Nm P)=P/bar(P).                    (10)

The second equality uses the literal identity P bar(P)=(Nm P) for invertible quadratic ideals. It also shows precisely why the rational scalar in(9) must be retained before taking the positive square root.

## 3. Cancellation by the canonical norm-one half

Set V=A_2/(P A_1). Using A_i/bar(A_i)=G_i and(10) gives

    V/bar(V)=O.                                    (11)

Moreover V is a unit at every p dividing N. Outside N the local orders are maximal. A conjugation-invariant fractional ideal has equal exponents at a split pair, hence a rational principal contribution; at an inert prime it is also rational principal. Only the known ramified helpers may leave an odd exponent. Therefore

    V=(c) R2^epsilon2 R17^epsilon17                 (12)

for a nonzero rational c and epsilon's in{0,1}, after absorbing even helper exponents into c. In particular,

    H_2/H_1=(s) V^(-1).                             (13)

This proves the claimed helper-only discrepancy, including arbitrary powers and nonmaximal places in N. The unit guard in(5),(8) is indispensable: if P were allowed an unknown ramified component, P/bar(P) would forget that component and(12) would no longer have only known helpers. No uniqueness claim for arbitrary literal ideal squares at the conductor is used.

## 4. The paid output and the coupled carrier flip

The proof does not acquire U, s, or a large spin representation. They certify that a finite test on the ALREADY WRITTEN ratio H_2/H_1 succeeds. Reduce that proper invertible ideal and compare it against the two possible helper classes in the2N branch, or the at most four in the34N branch. Proper positive binary-form reduction supplies the equivalence and its principal K-scalar; verify the resulting literal ideal identity by HNF. These are polynomial bit operations in logN and the written ideal heights. If a conductor multiplier/invertibility test instead returns a proper factor, retain that ordinary factor exit. The output is an explicit helper label and principal cochain, not a class-equality oracle or an exponential Clifford computation.

One can now compose with the [coupled-target single-prime flip](/tmp/coupled-target-comparison-of-one-flipped-carrier-prime-discussion.md). There J=P1 P2 and J'=bar(P1)P2 have the same rational norm, and the TWO full glues use the specified common quadratic space, theta-action and native plane. With one common standard target, their spinor line is identical and F'/F=(1/p1)P1^2. The canonical intersection half changes by class[P1], so H'P1/H is principal. Replacing either common-target standardization by an independently acquired standardization of that SAME corresponding lattice invokes(13). Hence the independent outputs still satisfy that H'P1/H is principal times a known helper class, with an acquired cochain by the same finite test.

This composition does not compare arbitrary different full discriminant planes or assert that the geometric half matches a separately supplied oriented-conic half. Those require an actual transport of the input lattices and their orientations. It also does not forbid other operations from producing useful two-torsion. It proves that the stated same-input gauge freedom and the stated coupled carrier flip supply no nonhelper ambiguity.

All constructions and all proof choices depend only on the public input. No private square root is revealed, and no useful relation probability is inferred. The actual postprocessing is polynomial after the two compact contractors; their separately charged native quarter-budget acquisitions are unchanged. The Clifford rescaling and conceptual spinors are proof devices, with no uncharged output or numerical inventory. No experiments, executable mathematical tests, archive changes or Git operations were used.
