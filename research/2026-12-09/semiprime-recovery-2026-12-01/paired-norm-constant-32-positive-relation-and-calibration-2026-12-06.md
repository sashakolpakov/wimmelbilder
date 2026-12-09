# A positive paired relation at constant 32 and its exact calibration gate

Date: 6 December 2026. Ordinary finite algebra. This is an explicit integral parameter family, not an acquired source, selector, or matching-frequency theorem.

## 1. Completed provenance and claim

The completed pair-norm note treats a different reference-power family. The quadratic-tower note supplies the old scalar square criterion in a quadratic extension. Neither supplies the family below. Source7151 has constant two, and theorem9d42 concerns only that constant and unchanged parameter; its conclusion is not transferred to constant32.

| Completed input, relative to /Users/sasha/rumor/ | SHA-256 |
|---|---|
| wimmelbilder/notes/pair-norm-completion.md | 9773ca2df23dc3bce94f3c751380d876b29c236f21e59852bf3b1155be1ad4ef |
| wimmelbilder/notes/quadratic-tower-square-kernel.md | bb38cd7eea63d5a365ba1bdc65a0115cd90afca2d8cf1bb665fbea218de6a9ff |
| semiprime-recovery-2026-12-01/paired-norm-forward-source-and-joint-admission-2026-12-06.md | 7151a523910d96b0dba066bce56ee64dd0686b981ea36a029d9df15232d0191b |
| semiprime-recovery-2026-12-01/paired-matching-elliptic-family-rational-sections-2026-12-06.md | 9d42bbf3b7d14204b26645a0c62f61475e7f09dfd11435e8fc2dfa65a4d27be1 |

The first two were read entirely for this check. The last two were previously read or authored in full and their bytes rechecked. ROOT proposed changing the constant and independently identified the D=32 section. The author derived the integral family and calibration calculation. The shared-coefficient agent independently expanded the general section certificate; expected-lattice independently checked the fixed-D identity and irreducibility before the final whole review. These contributions are disclosed, not relabeled as independent rediscoveries. No literal predecessor for this constant32 integral family was located in the bounded provenance check.

For every integer k≥1 put

    b=4k, a=b², C=2+a²/32=2+8k⁴, c=a+C,
    f(X)=32+(X²−a)²(X²+C).                                  (1)

Then f is irreducible of degree six and positive on the real line. In K=Q(theta), f(theta)=0, the two atoms theta−b and theta+b are individually nonsquares, but their product is square. This is a finite algebraic assertion; modular calibration is separately addressed in §5.

## 2. General norm calculation

For positive rational D,C, assume f=D+(X²−a)²(X²+C) is irreducible of degree six, with a=b² and b nonzero. Put eta=theta², u=eta−a, c=a+C and F=Q(u). Then [F:Q]=3, K=F(sqrt(eta)), and

    u³+cu²+D=0,
    Norm_F(u)=−D,   Norm_F(eta)=−(D+Ca²),
    Norm_F(v)=D(D+Ca²),   v=u eta.                           (2)

The individual atom norms in K are D. For nonsquare D this excludes singleton squarewords. The element u is nonsquare in F because its rational norm is negative. The old quadratic-extension test then says that the pair is square in K exactly when v is square in F.

The characteristic polynomial of v is

    Z³−Cc Z²+D(a−2C)Z−D(D+Ca²).                             (3)

For verification, Tr(u²)=c², Tr(u³)=−c³−3D, and Tr(u⁴)=c⁴+4cD. Thus Tr(v)=Cc and e2(v)=D(3a−2c)=D(a−2C); (2) gives its norm. The element v has degree three, since a rational v would give a quadratic equation for u.

In the special case C=Dw with D,w positive integers, the exact trace criterion is

    A=1+wa²=sigma²,   sigma a positive integer,
    (tau²−Dwc)²−8D sigma tau−4D(a−2Dw)=0,
    tau an integer.                                         (4)

Indeed a square root gamma of v is integral and its sign can be chosen with Norm(gamma)=D sigma. If tau=Tr(gamma) and kappa=e2(gamma), then Cc=tau²−2kappa and D(a−2C)=kappa²−2D sigma tau. Conversely (3) and (4) show that gamma=(tau v+D sigma)/(v+kappa), with kappa=(tau²−Dwc)/2, squares to v. Its denominator is nonzero because v has degree three.

The integral-w restriction matters: (1) has

    C/32=(1+4k⁴)/16,

which is never an integer. Family (1) therefore belongs to the general integral-C problem, not to the integral-w subcase of (4).

## 3. A literal square certificate and its section origin

For (1), define

    R=(a+16)/4,  h=a+8,
    B(U)=U²+(c−a/4)U+h.

Direct polynomial expansion gives the identity

    B(U)²−R² U(U+a)
      =(U³+cU²+32)(U+c−a/2).                               (5)

Consequently

    gamma=B(u)/R
      =[4u²+4(c−a/4)u+4(a+8)]/(a+16)

satisfies gamma²=u(u+a). Since eta=u+a=theta², the element

    zeta=gamma/theta

has square u=(theta−b)(theta+b). All denominators in these field identities are nonzero: a+16>0, and f(0)>0 gives theta≠0. The root zeta is integral, since its square u is integral. These are field identities, not an assumption of an externally supplied root.

The norm in (2) specializes to

    32(32+Ca²)=(a²+32)².

The displayed gamma has positive rational norm a²+32. To check the sign, the cubic U³+cU²+32 has just one real root, and it is negative: its critical values at 0 and −2c/3 are32 and32+4c³/27, both positive. At that root u²+cu=−32/u>0, so B(u)=u²+cu−a u/4+a+8>0; the complex-conjugate contribution to its norm is positive. Its trace is

    tau=a²/32+a/2+6=8k⁴+8k²+6.

This certificate comes from an actual rational section of the changed matching curve, not from a section of the old D=2 curve. In general, writing a square root of v as x+y u+z u² and putting h=x/z, delta=y/z−c, R=1/z gives

    R²=delta²+2h,  c=h²/D−2delta,
    aR²=2h³/D−2h delta−D.                                  (6)

Here z cannot be zero, by comparing the constant and u coefficients in the square equation. On the nonzero-t chart, (6) reduces to

    Lambda²=(t²−1)²−4b⁶/D,
    x_E=2(t²−1+Lambda), y_E=2t x_E,
    y_E²=x_E³+4x_E²+(16/D)b⁶x_E.                            (7)

For example, one may set t=(2h²−D delta)/(D R) and Lambda=2a(a delta+h)/(D t). The two directly verifiable identities are

    (a delta+h)²=(2ah+D)(h²−aD)/D,
    D(2ah+D)R²=(2h²−D delta)².

For D=32 the rational point

    (x_E,y_E)=(2a,a²+4a)

gives t=1+a/4 and Lambda=a/2−a²/16. Inverting this chart yields h=a+8, delta=−a/4 and R=(a+16)/4, precisely (1) and (5). No assertion about unexamined chart boundaries or all sections is needed for this verified family.

## 4. Irreducibility, signature, and the exact two-row kernel

Let U=u/2. Under (1) its monic cubic is

    U³+A_k U²+4=0,       A_k=4k⁴+8k²+1≥13.                (8)

A rational root would be an integer divisor of four. Positive candidates 1,2,4 give positive values. At −1,−2,−4 the respective values are A_k+3, 4A_k−4, and 16A_k−60, all positive. Thus (8) has no rational root and is irreducible. Hence F has degree three.

The polynomial 32+(Y−a)²(Y+C) has no real root Y≥−C, since its value is then at least32. It has a real root because its degree is odd. Therefore some real embedding of F sends eta=u+a to a negative number. A square in F is nonnegative under every real embedding, so eta is nonsquare in F. The extension K=F(sqrt(eta)) has degree six, and f is its monic minimal polynomial. This establishes irreducibility without an Eisenstein claim for the new coefficients.

For real X the expression in (1) is strictly positive. Thus K is totally complex. Finally

    Norm_K(theta−b)=Norm_K(theta+b)=32

is nonsquare in Q, so neither atom is square. Identity (5) proves that their product is square. Their entire binary square kernel is therefore exactly the one-dimensional space spanned by (1,1). No rank or class-group hypothesis is involved.

## 5. The unchanged modular map leaves a real compatibility condition

Use only the already completed circle law from source7151. Thus N is odd, its prime divisors are at least37, beta is uniform on its actual support S'_N, and conditional on beta the original private pair satisfies

    x²=1−beta,  y²=1+beta,  Z=xy,
    Z²=P=1−beta²,

with Z uniform on all 2^r roots of P, where r is the number of distinct primes dividing N. In particular beta and P are units. Keep the intended public map theta→1 and choose any positive multiple of four b congruent to beta modulo N. Formula (1) then fixes C; it is not free to be chosen independently modulo N.

The necessary and sufficient congruence f(1)=0 is

    G(beta)=1024+(1−beta²)²(beta⁴+96)=0 mod N,
    G(B)=B⁸−2B⁶+97B⁴−192B²+1120.                         (9)

Indeed 32f(1) is this expression, and32 is a unit. This condition is unchanged by every lift b≡beta modN. Enlarging the integer lift interval cannot remove it for this family.

On (9), differentiation gives

    f'(1)=4P(1+C)+2P²=2(P³−64)/P mod N.                    (10)

Thus the old P³−4 derivative gate does not imply the new derivative gate. One must separately require P³−64 to be a unit if invoking the old unramified-map/trace-dual interface. This is an actual different condition, not an inherited guarantee.

There is also a direct regular evaluation of the supplied certificate. Its denominator R=(a+16)/4 is a unit under (9) and the stated prime cutoff. To prove this, regard the right side of (9) as the polynomial G_a(a)=1024+(1−a)²(a²+96). If a modulus prime divided a+16, (9) would force it to divide

    G_a(−16)=102752=2⁵·13²·19,

contradicting that the prime is at least37. Therefore

    z=[4P²+4(c−a/4)P+4(a+8)]/(a+16) mod N                 (11)

is legal. Identity (5), u=P and theta=1 show that z²=P. The numerator and denominator use only public beta, its chosen integer lift and N. This particular readout therefore does not require (10) to be a unit; condition (10) is required only if transferring that stronger old interface. No arbitrary rational denominator is assumed invertible.

Conditional on any selection depending only on beta and these public quantities, the old Z=xy still has its full original root fiber. If a record satisfying (9) has actually been acquired, comparison with (11) has the old mixed-sign success probability 1−2^(1−r). This conditional reader statement does not supply the probability or cost of acquiring (9).

For a precise indication of the remaining restriction, G has degree eight and leading coefficient one, so at any prime ell it has at most eight roots modulo ell. The old support has |S'_ell|≥(ell−33)/4, and its allowed residues lift uniformly to every ell-power. Projection to that prime therefore bounds the probability of the necessary event (9), under the unchanged accepted label law, by

    min(1, 32/(ell−33))    for each ell dividing N.           (12)

This argument counts roots only modulo ell and then allows all their lifts; it does not assert at most eight roots modulo a prime power. It bounds this compatibility event only, excludes all early factor exits, and does not cover changed labels or a different selection/source law. No algorithmic lower bound follows from (12) alone.

The outcome is thus a positive irreducible integer family with a nondefining field square certificate, but no acquired matching source. Its exact unchanged-map congruence remains restrictive, and its original-fiber reader is justified only conditional on actually obtaining a compatible public record. The expected quarter-exponent objective remains unproved.

## 6. Preservation and limits

Only the finite family (1), its identities and its calibration interface are claimed. No new supplier, inverse sampler, derivative compiler, oracle, favorable class distribution, or matching-rate premise was introduced. Rational C/32 was not relabeled as integral w. No factoring/source instance, numerical search, build, Git operation, C optimization, or historically stopped task or partial was used. The fixed identities were derived by algebra; independent checks are disclosed in §1 and a final whole review is separate.

This file was exclusively created at a new path. An initial long append call was aborted before dispatch; bounded appends subsequently saved the actual text. The completed predecessors and the unchanged-D rational-section theorem remain untouched.
