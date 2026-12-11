# Exact native quaternion normalizers from smooth quinary targets

LOCAL static application of the acquired [five-variable rational point source](/tmp/five-variable-isotropy-from-a-two-prime-border-and-a-binary-discriminant-form-discussion.md) and the section “Arbitrary smooth targets and a sufficient precision for singular targets” of [the congruence-repair source](/tmp/ramified-congruence-conditions-on-binary-hermitian-unit-vectors-discussion.md). Let N be odd and use the written Hamilton order O=Z+w(Z^3) with norm s^2+x^tGx, where G is positive integral, has Smith invariants (1,N,N), and detG=N^2. Let J={s+w(x):s=0 modN, Gx=0 modN}. The acquired [canonical-order construction](/tmp/a-canonical-clifford-overorder-for-a-ternary-smith-one-n-n-lattice-discussion.md) supplies its multiplication and the etale quotient O/J.

There is an expected polynomial bit algorithm which returns a verified proper factor of N or a rational quaternion j satisfying

    Nm(j)=N,   j in J_p,   O_p j=j O_p=J_p
                         for every p dividing N.       (1)

Its written O-coordinate denominators are coprime to N. Here O_p and J_p denote p-adic localizations; no global integrality or global principalization of J is asserted. The algorithm need not sample a uniform norm shell. Both constructions below retain all modulus and precision costs, and apply at every native prime power, including nonmaximal quadratic-order cases.

## The smooth-target contract being used

For a nonsingular integral quadratic matrix Q, an already acquired rational zero, and a written target T with a named coordinate a unit modulo an odd m, the cited repair produces an exact rational zero with that affine residue whenever T is smooth and isotropic modulo m. In its notation g=gcd((2QT)_i)_(m)=1 in this case, so the input precision is exactly m, not an unprovided higher lift. Its internal content, minor, and reflection calculations can use larger moduli, but their bit lengths are bounded polynomially in the given matrix, point, and log m. The target is held fixed through these trials. In fixed rank, compact targets and the cited linear-height quinary source give output bit length O(input bit length), with absolute fixed-rank constants.

We use this general smooth-target section, rather than the earlier two-functional estimate that excludes the small primes 3 and 5. At an odd prime the primitive quadratic avoidance polynomial passes with probability at least 1-2/p, so its all-prime product still gives polynomial expected work. Alternatively those fixed small primes may be tested first in a factor search.

## Direct construction after the first forced minimization

Compute K={x in Z^3:Gx=0 modN} by HNF and let C be a basis matrix. It has index N. The first forced preimage of the norm-N equation is

    Omega1=N Z direct-sum K direct-sum Z.

After dividing its Gram by N, the written integral form is

    Q1=N s^2+x^t Hx-Y^2,     H=C^t G C/N.             (2)

The matrix H is positive integral with determinant N and native Smith profile (1,1,N). Thus its reduction has a nonsingular two-dimensional part over Z/N. Unit-pivot diagonalization finds a written two-variable unit subform a U^2+b V^2 modulo N, or a proper gcd factor. A pivot can be found by testing diagonal vectors and sums of two basis vectors: if every tested norm is zero modulo a native prime, polarization makes the entire Gram zero there, contradicting the required unit rank. Proper gcds are retained as factor exits; a full gcd is not treated as a unit. Repeating after the first orthogonal projection acquires the second pivot. All dimensions are fixed.

The unit modular norm supplier gives a U^2+b V^2=1 modN. Use these coordinates in H, set s=0 and Y=1, and choose compact integer lifts T. This is an isotropic target for Q1 modulo N. Its Y derivative is -2, so it is smooth at every native prime and requires only precision N. Acquire any rational zero of (2) by the quinary source and apply smooth-target repair with Y as affine coordinate.

Pull the repaired point P back to the original equation. Then

    j=(N P_s+w(C P_x))/P_Y.                           (3)

Its norm is exactly N. The denominator P_Y is a native unit; the scalar numerator is divisible by N and its pure coordinate lies in K. Hence j is native-integral and belongs to J at every p dividing N. The recorded matrix C, target, and repair all have polynomial bit cost; in fixed rank their output heights remain linear in the combined written input height. No later LLL, border, or intersection law is assumed.

For the final ideal assertion in (1), use the verified local presentation O_p=O_E+O_E j0, J_p=N O_E+O_E j0, where j0 normalizes O_p and Nm(j0)=N times a native unit. Since j is in J_p, j=j0 v with v integral and of unit norm. Thus v is an O_p unit, and j generates J_p on both sides. This conclusion is at every exponent v_p(N), not only at squarefree primes.

## A second route by exact normalization of a radical generator

The [native denominator decoder](/tmp/decoding-a-native-denominator-crossing-in-the-canonical-quaternion-order-discussion.md) acquires a radical generator j0 with Nm(j0)=N u, where u>0 is a native unit, in expected at most three factor-or-generator trials. There is a useful general auxiliary operation: for every positive written rational r of native-unit numerator and denominator, acquire v in O_p^* for all p dividing N with exact norm r.

Indeed, find a pure vector e whose norm a is a native unit, using the same pivot-or-factor procedure on G. Solve s^2+a z^2=r modN by the unit modular norm source. This supplies the quaternion residue alpha0=s+z w(e). After clearing the rational norm target by a denominator coprime to N, the five-variable form Nm(alpha)-r Y^2 is integral, positive in four coordinates and negative in Y. The target (alpha0,1) is isotropic modulo N, and its Y derivative is the native unit -2r times that clearing denominator. One quinary point and smooth-target repair therefore give the exact norm-r quaternion with native-unit denominator. Norm r being a unit makes its conjugate divided by r an integral local inverse. The same argument accepts any supplied quaternion residue alpha0 of norm r modulo N, holding it fixed through the repair.

Apply this operation to r=1/u and put j=j0 v. Then Nm(j)=N, j is in J locally, and it has the asserted exact-depth generator property. This normalization uses neither a factorization of u nor a scalar square root of u. Its matrix heights, target precision N, and output heights have the same fixed-rank bounds as above.

## Scope of the acquired output

The constructions provide actual written elements and exact norm equalities. They make repeated exact-norm-N normalizer proposals available, including public dependencies between their supplied smooth targets. Their quotient is always a native order unit: if j1 and j2 both satisfy (1), then j1^(-1)j2 lies in O_p^* at every native prime. The induced involution on the residual etale algebra is the existing normalizer involution. Producing j does not select a primitive idempotent of that algebra, and normalization does not create a native denominator crossing.

Likewise every acquired exact positive unit-norm-target representative in the preceding section is a native order unit. Products and inverses remain in that group. A further arithmetic operation on several such outputs may still be proposed, but no productive incidence or all-input quarter-budget success bound is inferred here. The prior forced-minimization, denominator-decoder, and Cayley-depth manuscripts are unchanged. This note uses symbolic proofs only, with no executable mathematical tests or archive mutations.
