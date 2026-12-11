# Halving the correction between real unimodular eigenlattices

LOCAL static corollary to the [compact pure-spinor contractor](/tmp/compact-pure-spinor-line-ideals-from-a-good-native-graph-discussion.md). The literal comparison ideal between the two real unimodular ambient lattices need not have norm one. Its norm is nevertheless a rational square outside the known ramified helpers. This gives an explicit public class half of the entire comparison correction, up to those helpers, without factoring its norm. It removes that correction from the spinor determinant identity; it does not supply the full even-rank glue or remove a fresh ideal used to acquire that glue.

Use O=Z[theta], theta^2=-n, n=2N or34N, with N odd and prime to34. Let V be a rational positive quadratic space of dimension2k, where k is EVEN, and let T be skew-adjoint with T^2=-nI. Supply two integral unimodular real lattices Lold,Lnew in V, with Lold projective and theta-stable. Assume they agree at every prime dividing N; in the application their discrepancy is supported on the acquired denominator integer Q with gcd(Q,N)=1. A proper denominator gcd is a factor exit; a full gcdN is not relabeled as a unit case.

In V tensor_Q K take the common theta-eigenspace. Let Eold and Enew be its saturated intersections with Lold tensor_Z O and Lnew tensor_Z O. Their relative determinant ideal F is computed in ONE common K-volume:

    det(Enew)=F det(Eold).                            (1)

Keep F literally, before any principal representative reduction. Moving an arbitrary principal factor into F can change its norm squareclass. Such factors belong in the separate saved scalar alpha. At native conductor places Eold=Enew, so F=O. Outside them the orders are maximal and these saturated modules are projective. HNF and the determinant-coordinate flag used in the compact source compute the exact invertible fractional ideal F.

## 1. Norm one is not forced

There is a local counterexample to the stronger claim. At an odd p not dividing n use a real hyperbolic basis(e1,e2,f1,f2), with B(ei,fj)=delta_ij. Let A=[[0,-n],[1,0]], and let T act by A on the e-plane and by -A^t on the f-plane. Set

    w=e1+(p^2/2)f1,       v=w/p.

Then B(v,v)=1. The actual unit-neighbor construction gives

    Lnew=<p^(-1)e1,e2,pf1,f2>,

which is integral and unimodular. Over O at p, theta-eigenvectors u=theta e1+e2 and z=f1-theta f2 give

    Eold=O u direct-sum O z,
    Enew=O u direct-sum pO z.

Thus F=(p) and Nm(F)=p^2, for either a split or an inert p. The new real lattice is not theta-stable. This is a symbolic local example of the actual neighbor formula, not a numerical experiment or a global success-frequency claim.

## 2. The square-norm invariant

At an odd unramified inert prime, the norm valuation of any fractional O-ideal is even. Consider instead an odd split prime p not dividing n. The two embeddings theta mapped to plus or minus its p-adic root give complementary eigenspaces V+,V- over Q_p. Since Lold is theta-stable and 2theta is a unit, its two eigenlattices are complementary and paired perfectly.

The new saturated eigenlattices A+=Lnew intersection V+ and A-=Lnew intersection V- are primitive maximal isotropic sublattices. Choose bases. Their combined determinant relative to Lold has valuation v_p Nm(F). Since both real ambient lattices are unimodular, this equals

    v_p[Lnew:A+ direct-sum A-].                       (2)

If Y is the pairing matrix between those two bases, the Gram matrix of their sum is [[0,Y],[Y^t,0]]. Comparing its determinant with the unimodular ambient determinant gives that (2) is v_p det(Y).

Adapt an integral hyperbolic basis of Lnew to A+. This is possible since p is odd and A+ is primitive. Write a basis of A- as columns[X;Y]. The two eigenspaces are complementary over Q_p, so their intersection dimension is zero. Because k is even, they lie in the SAME component of the maximal isotropic Grassmannian. The primitive module condition preserves this component on reduction modulo p.

An integral upper unipotent fixing A+ can therefore make X a unit matrix modulo p. To see existence, put the two reduced maximal isotropic spaces into the standard intersection form; the remaining skew block has even size and can be chosen invertible. Lift that skew matrix to Z_p. This shear leaves Y unchanged. Isotropy now says that Y X^(-1) is alternating. Consequently

    det(Y)=det(X) Pf(Y X^(-1))^2,
    v_p Nm(F) is even.                               (3)

This is an exact all-valuation DVR argument. It is not only a residue-field count. Unknown ramified or conductor primes lie in N, where F=O by hypothesis. Hence the only possible odd norm valuations are at the known ramified helpers2, and17 in the34N branch. The dyadic discrepancy of the free hyperbolic reference is also confined to this helper support.

## 3. The actual half and its scalar

Compute the positive rational ideal norm Nm(F) exactly. Let e2 be its2-adic valuation modulo2, and in the34N branch let e17 be its17-adic valuation modulo2, choosing each in{0,1}. Put

    R=R2^e2 R17^e17,    R2=(2,theta), R17=(17,theta).

The17 factor is omitted in the2N branch. By (3), the positive rational number Nm(F/R) is a square. Its exact rational square root r is acquired by integer square roots of its numerator and denominator. Set

    G=F/[(r) R],          Nm(G)=1,
    C=G intersection O.                              (4)

There is no factorization of the possibly large norm in this step. The ideal G is a unit at every unknown conductor place. At a maximal inert or ramified place its norm-one condition forces exponent zero. At a split pair its exponents are a,-a, so C has exponents max(a,0),max(-a,0). Therefore the following are literal ideal identities:

    G=C/bar(C),
    C^2=(Nm C) G,
    F=(r/Nm C) R C^2.                                (5)

HNF acquires C and Nm C, and exact multiplication verifies (5). In particular C is the public class half of F/R, with its actual principal cochain. The formula applies to fractional F and negative helper valuations as well; reducing those valuations modulo2 merely changes the rational square root r.

## 4. Substitution in the compact-line record

Keep the free-reference compact identity in its literal form

    Jspin^2=(alpha) det_O(M) F.                       (6)

Here F is the common-volume comparison of (1), including its dyadic reference correction, and alpha retains all separate basis scalars. Combining (5) and (6) gives the explicitly acquired ideal

    H=Jspin C^(-1),
    H^2=(alpha r/Nm C) det_O(M) R.                   (7)

For a projective nonfree reference the unchanged factor det(P)^(-1) remains on the right. The doubled free eight-block removes that separate reference factor; it does not alter the proof of (3).

The compact contractor, the norm computation, helper extraction, exact rational square root, ideal intersection and cochains all have polynomial written cost after the supplied lattices. The optional factorization of the small real-neighbor denominators has the earlier quarter-budget invoice, but (4)-(5) do not require factoring the new norm. Known-support theta-stable repairs are not silently substituted for the actual Lnew: they change the eigenmodule and its correction and would need their own ledger.

In particular, if an acquired full-glue construction has determinant class D times a fresh factored-carrier ideal J, equation(7) supplies a public half of D J times a known helper label. The new carrier J remains present. A finite batch may combine helper labels by F2 linear algebra, but any further carrier parity or norm-dependency condition remains explicit. No useful relation probability or all-input factoring theorem is inferred here.

The split-prime parity and the norm-one ideal half were independently checked with the ramified supplier and ROOT. This corollary keeps the earlier compact source unchanged. No arithmetic experiments, executable mathematical tests, archive changes or Git operations were used.
