# Norm-one vectors and the parity of saturated native lines

LOCAL continuation of [partial Hermitian gluing and factored lines](/tmp/partial-hermitian-gluing-and-factored-short-line-support-discussion.md). The new [five-variable isotropy source](/tmp/five-variable-isotropy-from-a-two-prime-border-and-a-binary-discriminant-form-discussion.md), 16858 bytes, SHA256 `95e58f182369d3fee9cf1e232554cf3f250c522cdcbc500379d6fbddf27e9705`, supplies an actual rational norm-one vector in four acquired short real directions. Its denominator q has logarithmic size O(sqrt(log n)) in that short integral basis, so q is completely factorable within the quarter budget. The following records the extra exact ideal information, a paid sufficient half test, and a symbolic countercheck to an unconditional half inference. It does not prescribe the output law of that isotropy algorithm.

## Exact line ideals

Let O=Z[theta], theta^2=-n, n=2N or 34N, with N odd and prime to 34. The actual lattice L has positive Hermitian metric h, integral real pairing, theta L contained in L, and theta h(L,L) contained in O. Suppose h(v,v)=1 and let q be the LEAST positive integer with w=qv in L. Acquire q by clearing and reducing the rational coordinates in the written integral basis. Then h(w,w)=q^2.

The vector w is primitive over Z. If w=ell u for a prime ell and u in L, integrality of h(u,u) implies ell^2 divides q^2, so ell divides q. This would contradict minimality of q. Compute the saturated ideals

    I={alpha in K:w alpha is in L},    A=I^(-1),
    J={alpha in K:v alpha is in L}=q I=q A^(-1).

The native multiplier-order check either gives a proper conductor factor or certifies invertibility. On the latter branch A is integral and the earlier theta h argument gives

    a=Nm(A) divides q^2,
    s=q^2/a is a positive integer,
    J bar(J)=(s).                                    (1)

All three ideals and the equalities are acquired by HNF. The unit vector's saturated line has Hermitian ideal metric (s), and real determinant n s^2. The equality h(v,v)=1 does not assert that this entire line module is Hermitian selfdual; that stronger property is exactly s=1.

Factor q and test its prime divisors against N. In the intended sufficiently large regime q<N, so a shared prime gives a proper factor. After these exits, every prime supporting A is away from the unknown conductor. The known ramified helpers are handled explicitly. Thus the complete ideal factorization of A and all statements below use only supplied rational primes and maximal local orders there.

Primitivity of w implies A is not contained in ell O for any rational prime ell: the reverse inclusion after inversion would put 1/ell in I and w/ell in L. Consequently, at a split ell, at most one of its two prime ideals occurs in A; at an inert ell, neither occurs; and at a ramified helper the prime-ideal exponent is at most one. These assertions are not used at an untested nonmaximal conductor place.

## The acquired parity correction and a sufficient half

Use the factored exponents to write, literally,

    A=S B^2,                                         (2)

where S is the product of the prime ideals occurring with odd exponent. S is primitive and squarefree as an ideal. Its rational norm is the squarefree kernel of a, which by (1) is also the squarefree kernel of s and divides the radical of q. Both B and S, including their orientations at split primes, are written and factored. This is an actual corrected square decomposition with correction support contained in the acquired denominator.

If a is an ordinary integer square, then all exponents of A are even by the preceding split/inert/ramified analysis. Hence S=O and B^2=A literally. Equivalently it suffices that s be a square, since a s=q^2. This test and its half have polynomial additional work after factoring q. In particular a certified Hermitian-selfdual saturated line, s=1, gives this output.

This successful branch also has a factor-free HNF implementation: put b=sqrt(a) and B=A+(b). At a supported split prime, the primitive ideal A has one exponent 2e and the other zero, while (b) has exponent e on both branches; the sum has exponents e and zero. Inert and ramified support is absent on this guarded square-norm branch. Thus B^2=A. One may try this candidate even before factoring q: apply the native multiplier-order guard to B and verify B^2=A as a literal ideal identity. A successful verification supplies the half; a failed verification is not accepted as a half. The earlier conductor and prime-parity guards explain when success is guaranteed.

Without that test, (2) transfers the unresolved half problem exactly to S. A supplied public half T^2=(eta)S gives (BT)^2=(eta)A; a supplied principalizer of S is the special case T=O at the class level. The existing native oriented-halving operation can be used if its required modular root certificate for S is supplied. Factoring the small integer Norm(S) does not supply that root modulo the unknown N. None of these additional certificates is implicit in (1).

A known-support rescaling of J does not erase this correction. For instance, if an acquired fractional ideal T makes J'=J T have norm one, then J' can be decomposed, using its known split-prime support, as C/bar(C) with C integral. Thus [J']=[C]^2, but the retained identities are

    A=(q Nm(C)) T C^(-2),    [A]=[T][C]^(-2).         (3)

The normalizing correction T remains. Taking T=A/(q) simply gives J'=O and moves all of A into T. This is a paid normalization, not a half of A. Arbitrary changes of the line must keep their actual correction ideals and principal scalars in the [compression ledger](/tmp/comparing-two-public-compressions-of-one-native-determinant-discussion.md).

Padding the displayed denominator also preserves the unresolved parity. If q'=r q and w'=r w for a positive integer r, then I_(w')=I/r and A_(w')=(r)A. Its norm is r^2 a and q'^2/Nm(A_(w'))=s. Thus multiplying or squaring the displayed denominator cannot force the square-a test, and it leaves the ideal class unchanged. The primitive representation above removes this padding explicitly.

## An explicit native countercheck, including radical type

The following exact symbolic example disproves an implication from the lattice, square-denominator and radical identities alone. It does NOT assert that the quinary isotropy algorithm selects this vector, or model its distribution on independent canonical Haar-square inputs.

Take N=65, n=130, O=Z[sqrt(-130)], theta=sqrt(-130), and

    P=(73,theta-4),    Lambda=P e_1 direct-sum P e_2
                              direct-sum O e_3,
    h=diag(1/73,1/73,1).

The congruence -130=16 modulo 73 shows that P has norm 73, and P bar(P)=(73). Hence Lambda is positive projective Hermitian selfdual. Its determinant class is [P]^2. The genus character at 5 sends [P] and [bar(P)] to (73/5)=(3/5)=-1. Since every square class has character +1, neither class has a half. This uses the native norm-genus character already established in the [genus source](/tmp/native-genus-lifts-of-written-units-and-factored-norm-intertwiners-discussion.md).

Set

    v=(8,3,0),       q=73,       w=73v.

The identity 8^2+3^2=73 gives h(v,v)=1. Since gcd(8,3)=1, the saturation of v in Lambda is exactly P: both 8 alpha and 3 alpha lie in P precisely when alpha lies in P. The least positive integer in P is 73, so q is the least denominator. Therefore

    I_w=P/73,    A_w=73 P^(-1)=bar(P),
    Nm(A_w)=73,    s=73.                             (4)

This example also lies in the partially glued determinant-n regime. Put

    W=73(-3,8,57).

It belongs to Lambda, satisfies h(v,W)=0, and

    h(W,W)=73^2(1+57^2)=73^2*25*130.

Its residue is primitive modulo theta Lambda: 73 is a unit at n, and the vector (-3,8,57) is primitive there. Thus U generated by W modulo theta is a free isotropic rank-one summand. Define

    L=Lambda+O(W/theta).

This is the acquired partial glue of rank three, with integral real metric, theta h integral, and real Gram determinant 130. At primes away from n it equals Lambda. At native primes, v belongs to Lambda locally and has unit norm, so Lambda splits as O v plus its orthogonal complement; the gluing vector is in that complement. The saturated v-line is therefore unchanged at every place, and (4) holds in L as well. Moreover v, and hence w after its unit scaling at N, lies in the radical of theta h modulo theta at every unknown native prime. There is no mixed-radical gcd exit in this example.

Thus a rational unit vector, a completely factored small denominator, a primitive norm-q^2 vector, and even the everywhere-radical native type do not force [A] to be a square. The two repeated P rows in this example are not independent canonical private-half source rows; their genus is negative. The ambient determinant is nevertheless principal-genus. This scope is deliberate: the example tests the stated algebraic implication and leaves extra source-transcript information or a controlled choice of output open.

## What the new source supplies and what is still needed

The norm-one source supplies q, v, the actual factored line A, and the small correction S in (2), all within the stated quarter invoice. The direct half test a square is acquired and can be run on every output. Its acceptance rate is unproved. A useful strengthened supplier would additionally certify even ideal exponents, s square, a selfdual saturated line, or an actual public half of S; every option has an exact verification and a recorded cochain.

Even a successful half of A must still be used with the residual determinant and finite-glue records. It is not automatically a half of the original product of independent source classes. The odd-incidence ledger specifies that separate sufficient condition. No experiments, executable mathematical tests, archive edits or Git operations were used.
