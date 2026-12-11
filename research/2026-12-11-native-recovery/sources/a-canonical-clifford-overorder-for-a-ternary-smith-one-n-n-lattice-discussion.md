# A canonical Clifford overorder for a ternary Smith-(1,N,N) lattice

LOCAL static source. Supply a positive integral symmetric 3-by-3 Gram matrix G with Smith invariants (1,N,N) and det G=N^2, with N odd. The rational quadratic space is promised isometric to I3; no isometry is supplied. This is the ternary endpoint in [the prescribed Euclidean-space construction](/tmp/arbitrary-selfdual-real-lattices-and-prescribed-euclidean-ternary-spaces-discussion.md). The promise makes its rational even Clifford algebra Hamilton's algebra, split at every odd prime. It does not provide a rational norm-conic point or a matrix identification.

There is an explicit factor-free enlargement of its integral even Clifford order, of index N and reduced discriminant 4N. Its trace-zero norm lattice is exactly the original G. The remaining quadratic quotient at an odd p dividing N is split when v_p(N) is odd, but a root selecting its two factors has not thereby been acquired. The construction below uses only exact integer matrices and HNF. It is a positive first enlargement, not an order of the small discriminant required for the target factoring bound.

## 1. Multiplication and the original order

Use Clifford generators e_i with e_i e_j+e_j e_i=2G_ij. Put

    u1=G23-e2 e3,   u2=G31-e3 e1,   u3=G12-e1 e2,
    A=adj(G).

These are pure quaternions. In the basis 1,u1,u2,u3 the integral even Clifford order O0 has the multiplication law

    (s,x)(t,y)=(st-x^t A y, s y+t x+G(x cross y)).   (1)

Its conjugation is (s,x) mapped to(s,-x), its reduced trace is2s, and its norm is s^2+x^t A x. For example u1 u2=-A12+G13 u1+G23 u2+G33 u3; the diagonal case gives u1 u2=G33 u3. These signs fix the orientation of the cross product. Formula(1) follows directly by expanding the Clifford relations, so associativity is inherited from that algebra.

The trace pairing trd(xy) has matrix diag(2,-2A). Since det A=(det G)^2=N^4, its determinant is -16N^4. Thus the reduced discriminant of O0 is4N^2. This agrees with the usual integral even-Clifford convention: for q(x)=x^tGx, the ternary half-discriminant is4det G. The classical correspondence and discriminant convention are described in Gross--Lucianovic, Section4 and printed page8, [primary paper](https://people.math.harvard.edu/~gross/preprints/cubquat.pdf#page=5); the displayed multiplication and index calculations here are direct.

The Smith hypothesis implies A/N is integral. Modulo an odd p|N, G has rank one and A is zero. Hence the trace radical of O0/pO0 is the three-dimensional pure subspace. In a local unit-pivot diagonalization G=diag(a,p^e b,p^e c), its square is the line spanned by u1 and its cube is zero. The semisimple quotient at this stage is F_p, NOT F_p times F_p. The quadratic split quotient appears only after the enlargement below.

## 2. The written index-N overorder

Set H=A/N, an integral symmetric matrix, and define pure elements

    w(x)=u(Gx/N),       O1=Z direct-sum w(Z^3).      (2)

Because (G/N)H=I, this lattice contains O0. Its index over O0 is N, since det(G/N)=1/N. No saturation at unknown prime factors is needed. The identities

    G A=N^2 I,
    (Gx) cross (Gy)=det(G)G^(-1)(x cross y)

give the especially simple multiplication in the new basis:

    (s,x)(t,y)=(st-x^t G y, s y+t x+H(x cross y)).   (3)

Here (s,x) denotes s+w(x). In particular this is an integral order. Its pure norm matrix is G itself, and its trace-pairing determinant is -16N^2. Therefore

    [O1:O0]=N,        discrd(O1)=4N.                (4)

All bases, inclusions, structure constants and identities are acquired in polynomial bit time in the written G and logN. Formula(3) is valid without any Hamilton embedding or local square-root choices. Only the assertion about the rational ambient algebra uses the promise Q3 isometric to I3.

The evolving [prescribed Euclidean-space source](/tmp/arbitrary-selfdual-real-lattices-and-prescribed-euclidean-ternary-spaces-discussion.md) also constructs this SAME order directly as the even Clifford order of T=N G^(-1)=A/N, whose adjugate is G. Its dyadic completion is the same operation below. The additional content here is the explicit inclusion O0 into O1 and the trace-radical/local-idempotent analysis; this is not a second independent small-order supplier.

At two, O1 has reduced-discriminant valuation two, whereas Hamilton's maximal order has valuation one. If desired one can remove this known dyadic index by testing the fifteen nonzero cosets in O1/2O1: adjoin x/2, test index two and closure by HNF and multiplication. A maximal local overorder of index two exists, so a test succeeds. This gives a written order of reduced discriminant2N. It changes nothing at odd primes and does not address the input-sized odd factor N.

## 3. The exact odd-prime quotient

Let R=Z/N. The trace radical of O1 modulo N is acquired directly by a kernel:

    J_N={s+w(x): s=0 modN, Gx=0 modN}.             (5)

The scalar coordinate in(5) is divisible by N. The kernel of G over R is a free rank-two direct summand by the supplied Smith invariants. The trace pairing is associative, so J_N is a two-sided ideal. The quotient E=O1/J_N is a rank-two etale quadratic R-algebra. It can be written by HNF/Smith operations; no factors of N are needed.

For its local description only, fix an odd p^e exactly dividing N. Unit-pivot congruence elimination over Z_p gives

    G congruent to diag(a,p^e b,p^e c),
    a,b,c in Z_p*,      a b c is a square unit.     (6)

The last assertion follows from det G=N^2 and the determinant of the local basis change. This diagonalization uses no square roots: a unit vector is found from coordinate vectors and pairwise sums, then ordinary Gram elimination is used. After the first pivot the binary block has both invariant factors p^e, so dividing it by p^e gives a unimodular binary form to which the same process applies.

In the pure norm coordinates of(3), the first generator w1 has w1^2=-a and the other two generators have norms of valuation e. The quotient (5) is therefore

    E tensor Z/p^e = (Z/p^e)[t]/(t^2+a).            (7)

Its discriminant -4a is a unit. In particular its residual algebra is either F_p times F_p or F_(p^2). This is an etale statement about the quotient after the initial enlargement, not a diagonal square-root algorithm.

The rational algebra locally contains the quadratic algebra Q_p(sqrt(-a)). A second pure generator anticommutes with w1 and has square -p^e b times a unit; it gives the usual presentation as that quadratic algebra plus its conjugate-linear generator. If -a is a nonsquare modulo p, the quadratic extension is unramified and the norm valuations are even. An odd e would therefore make this quaternion algebra division: in the presentation the parameter has odd valuation and is not a quadratic norm. This contradicts the Hamilton promise at odd p. Consequently

    e odd  implies  -a is a square modulo p.       (8)

For even e there is no such implication. In the nonsplit case the valuation is even and all unit factors are norms from the unramified quadratic extension, so the ambient algebra is split. Thus even native powers can leave either etale residual type. This is why a uniform claim that the residual algebra always has two factors would be false.

## 4. What an idempotent would supply, and what is still missing

In the split case, writing a primitive idempotent of(7) is exactly the local choice

    e_plus=(1+t/r)/2,       r^2=-a mod p^e.         (9)

Conversely either of the two nontrivial idempotents determines that root. The existence promised by(8) is not its acquisition over an unfactored modulus. The unit modular norm supplier with nonzero right side does not supply the zero-norm selector(9).

There is a genuinely paid conditional terminal. Suppose the globally acquired E is split at every primary component and a written idempotent e in E selects one factor at each, with e and1-e each of R-rank one. Take the preimage of E e in O1. It is a written full two-sided ideal. Its right multiplier order is computed by linear integrality conditions and HNF. At a split local component O1 is conjugate to the Eichler order

    [[Z_p,Z_p],[p^e Z_p,Z_p]].

The preimage of one diagonal factor is diag(1,p^e)M2(Z_p), up to exchanging the two factors, and its right order is maximal. Thus the supplied idempotent prices maximalization at ALL odd input primes, including their powers. The known dyadic step above completes it. This terminal does not acquire e; it makes the remaining algebraic input precise.

The Eichler description follows without a hidden norm equation once the root in(9) is supplied: the two lifted idempotents diagonalize the quadratic unit subalgebra, the two off-diagonal generators have product of valuation e, and their rank-one coefficient lattices put the order in the displayed form. If the etale quotient is nonsplit at an even exponent, that terminal does not apply. A separate enlargement must account for that local type and valuation.

The trace radical, its full multiplier rings, and the canonical order(2) are all already written finite lattices. Their availability alone does not choose an idempotent or a maximal overorder of the required small discriminant. In particular the reduced discriminant4N or2N is still input-sized. No necessity theorem for every conceivable maximalization algorithm, factoring lower bound, or all-input quarter-budget supplier is inferred.

Two further exact scopes are useful. First, for a WRITTEN positive integer T with T^2 dividing N, set K_T={x in Z^3:Gx=0 modT} and adjoin w(K_T)/T to O1. Locally (6) makes this O_E+O_E j/T. It is an order of index T^2 over O1, reduced discriminant4N/T^2, and pure norm Smith invariants (1,N/T^2,N/T^2). HNF acquires it without factoring T or N. In particular a supplied square root T=sqrt(N) completes odd maximalization. This does not acquire an unknown square part; in the factoring application any known T>1 already divides N properly.

Second, suppose a rational pure vector has denominator coprime to N and positive norm d, also a unit at N. For odd e in(6), its reduction has d=a z^2 with z a residue unit. Equation(8) implies the Legendre symbol (-d/p)=+1. Even exponents contribute one to the Jacobi symbol. Therefore (-d/N)=+1 for EVERY such vector. A proposed useful target with Jacobi(-d/N)=-1 must cross the unknown native denominator boundary. The unit-denominator norm suppliers cannot attain that target under their existing local contract. This is an exact restriction on that contract, not a claim about unrestricted rational representation algorithms.

The initial eight-dimensional quadratic space in the motivating reduction is only promised isometric to I8. If a standard rational isometry and the five orthonormal vectors were already written, rational Householder reflections would directly standardize the ternary complement; that stronger input is not present here. All calculations above retain this distinction. No experiments, executable mathematical tests, archive changes or Git operations were used.
