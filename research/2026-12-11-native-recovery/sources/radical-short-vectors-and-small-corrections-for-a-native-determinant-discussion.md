# Radical short vectors and small native determinant corrections

This LOCAL static continuation gives an exact positive branch of the [partial Hermitian glue](/tmp/partial-hermitian-gluing-and-factored-short-line-support-discussion.md), final 19749 bytes / SHA256 4cf88b6a2084968dfaca45f02ac76eb39b032052313181fdee7b93d3fdbc9f7f. The branch converts an actually acquired short vector into a small, completely factored scalar correction for the ORIGINAL determinant. It tests an additional native radical condition. No lower bound on that condition's success probability is proved.

ROOT proposed testing this small-support interface. The ramified-sector co-reader had previously identified the special consequence of a radical rational norm-one vector. The Pfaffian calculation below supplies the literal determinant coordinate, arbitrary short integer norm, and the finite-module acquisition needed to feed the [incidence-aware native receiver](/tmp/pr4-pairing-and-incidence-aware-native-carrier-relations-discussion.md).

## 1. Input and the additional test

Let N be odd and prime to 34, n=cN with c=2 or 34, K=Q(theta), and O=Z[theta], theta^2=-n. All odd powers in N are retained. Supply the actual positive Hermitian selfdual projective lattice Lambda of odd K-rank k=2r+1, and its acquired maximal partial glue L. Work in a held rational K-basis with metric matrix H and literal determinant ideal D=det_O Lambda. Normalize the original ideals to be good at N using the existing recorded representative procedure. Thus D is locally O at every prime dividing N, and

    det H · Norm D = 1,
    det_O L = (theta)^(-r) D,
    det_Z Gram(L) = n,
    theta h(L,L) subset O.

The real pairing is Re h, without a factor of two. Choose k congruent to 1 modulo 4, so r is even. Adding at most two known principal selfdual lines before constructing the partial glue allows this choice without changing D's original class incidence. The actual local profile at N is an orthogonal sum of r theta h-unit blocks and one Hermitian-unit line. Therefore beta=theta h modulo (N,theta) is an alternating form of rank k-1 on the free module L/(N,theta)L over R=Z/N, with a free one-dimensional radical.

Take a public integral vector w in L of positive integer norm t. In the intended application it is an acquired short vector, with log t=O(sqrt(log n)), and t is completely factored at the existing quarter invoice. Test its factors against N. For sufficiently large inputs t<N, so a shared prime gives a proper factor. The remaining branch has t a unit modulo N.

Compute the row beta(w,L) in a written residue basis. The gcd of all its coordinates with N is either a proper factor, one, or N. A proper value is a factor exit. The branch treated here is exactly gcd=N: the row is zero modulo the FULL N, including all its powers. The gcd-one case is not accepted by this theorem. This is a deterministic test on an actual source output, not a postulate about its distribution.

## 2. Acquiring the native volume and its Pfaffian

HNF/SNF on the written theta-action and N gives L/(N,theta)L and a free R-basis. On the accepted branch w is a primitive residue vector. Indeed in the displayed native profile its coordinates on the theta h-unit blocks are multiples of theta; its norm modulo each native prime is the unit unary coefficient times the square of its remaining coordinate. Since t is a unit, that coordinate is a unit everywhere. Complete this residue vector to a free R-basis using unimodular row operations over Z/N, and lift the remaining columns to L.

Let V be the matrix of these K-vectors in the held original basis, with first column w. Its determinant gamma is nonzero, and V is an O-basis locally at every native prime by Nakayama. Consequently

    gamma0 = theta^r det V

is a local unit at every prime of N: it generates the good determinant D there. The element gamma0 has explicitly written rational coordinates with denominators prime to N; its real part is a rational native unit. This assertion uses the literal determinant-module equality above; it does not principalize D globally.

Replace every remaining column z by z-w h(w,z)/t. This is the written orthogonalization against w. Radical status implies h(w,z) is native-integral: (N,theta)O_p=(theta)O_p because c is a unit at p. Division by t preserves native integrality. The change of K-basis has determinant one. Write H_Y for the resulting complementary Hermitian Gram of rank 2r. The matrix theta H_Y is integral at every native place, and its reduction B modulo theta is alternating and nonsingular over R. Its nonsingularity follows equally from removing the unit unary direction from the stated minimal native profile.

Compute f=Pf(B) over R. It is a unit. This is polynomial ring arithmetic, with no factorization of N: one may use the usual Pfaffian recursion after simultaneous row/column unit pivots, splitting a proper gcd if encountered. At each stage a nonsingular alternating matrix has a unit entry after such factor-or-pivot tests. The operations use O(poly(k)) written arithmetic.

The exact determinant identities are

    det H_Y = Norm(det V)/(t Norm D),
    det(theta H_Y) = (-1)^r Norm(gamma0)/(t Norm D).

Reducing modulo N gives Norm(gamma0)=(Re gamma0)^2, since n is divisible by N. Since r is even and det B=f^2, the public unit

    R0 = Re(gamma0)/(t f) mod N

satisfies the certificate

    R0^2 t = Norm D mod N.                           (1)

Every quantity in (1) is actually acquired. No class half of a saturated line, no residual principalization, and no modular square root of Norm D were assumed. If one instead uses k congruent to 3 modulo 4, the same calculation gives correction -t. The rank choice above avoids that extra sign.

All quotient, completion, orthogonalization and Pfaffian work is polynomial in k, log N and the written input heights. Norm D, det V and Norm(gamma0) are not factored. The only integer factored for this branch is t, of logarithmic size O(sqrt(log n)), using the rigorous small-integer factoring invoice of the partial-glue source. Thus the extra test and certificate preserve its expected quarter budget.

## 3. Saturation, norm-one vectors, and output scope

The saturated line I={alpha:w alpha in L}, A=I^(-1), is still acquired and checked as in the partial-glue source. On its invertible branch a=Norm A divides t. Neither this fact nor the radical test asserts that A is a square ideal. In particular the earlier [norm-one saturation countercheck](/tmp/norm-one-vectors-and-parity-of-saturated-native-lines-discussion.md) remains valid. Equation (1) concerns the original determinant D, obtained from the whole complementary alternating Gram, rather than a half of A.

The output sufficient for the scalar native receiver is the positive rational correction d=t and its complete factorization. If a literal integral ideal J of norm t is also requested, its additional test is explicit: every inert prime in t must have even exponent. On that branch choose one of the known roots at each split prime, use the known ramified helpers, and acquire J with Norm J=t. Odd inert exponents can prevent such an ideal even though the scalar certificate (1) is valid. The scalar receiver itself requires no ideal of that norm.

For the acquired rational norm-one vector v from four short real directions, clear its actual denominator q to obtain w=qv in L. Then t=q^2. Factoring q costs the quarter budget, and the same radical test is applied to integral w. A shared prime with N exits; otherwise q is a native unit and the radical condition is unchanged by this scaling. On acceptance (1) yields

    (q R0)^2 = Norm D mod N.                         (2)

Thus this branch supplies a public root for the full original determinant, not merely a factored small correction. Its computation sees only the public lattice, vector, gluing choices and public randomness. For D with odd incidence in independent canonical private-half rows, the existing receiver compares (2) to their private product and gives a verified factor with its stated conditional probability. The theorem does not assert that the norm-one algorithm reaches this branch with useful probability.

More generally, for several accepted integer-norm outputs, their factored t values and certificates (1) can feed the exact correction-parity matrix. Repeated outputs for the same determinant retain that SAME original incidence; they are not new private rows. The measured useful dimension remains the image of the correction kernel under the original-incidence map.

## 4. What happens when the test fails

On the gcd-one branch, the saturated orthogonal lattice Y=L intersection (Kw)^perp has a two-dimensional native beta radical. Its full even-rank alternating determinant vanishes modulo native primes, so the invertible Pfaffian used in (1) is not available. This statement concerns Y, not an arbitrary orthogonalized K-basis, which need not be native-integral on this failed branch. Choosing an arbitrary different complement changes its Schur-complement norm; it does not justify substituting t in the determinant formula.

The always-acquired record remains the literal line/complement ledger. In class notation, with Q=L/(wI),

    [det Q]=[D][A].

Recorded wedge scalars and a good representative E of det Q give an explicit native-unit gamma with E=(gamma)D A. Taking norms therefore supplies

    Norm D = (Re gamma)^(-2) Norm E / Norm A mod N.   (3)

The support of Norm A is factored and small; the residual Norm E in (3) is not thereby factored, square-rooted, or canceled. A public certificate u^2 d_E=Norm E would transfer to d=d_E/Norm A, with its actual support charged. Norm-one normalization and diagonal metric reset do not remove E. The existing fixed-fraction descent can provide further short line and glue records, but retains the determinant of its remaining positive-rank module.

One can force radical membership by intersecting L with the radical preimage. Its index at N is N^(k-1), so its real Gram determinant is n N^(2k-2). The generic LLL guarantee there has squared norm at most 2^((2k-1)/2)(n N^(2k-2))^(1/(2k)), whose logarithmic bound is of order log N at k comparable to sqrt(log N). Thus that particular forced-submodule construction loses the established small-norm invoice. This is a bound on the available guarantee, not a lower bound on its shortest vector or on other algorithms.

The positive output is the tested radical branch and its exact small-support certificate. Acquiring enough such branches, or otherwise eliminating the residual E with small support and odd original incidence, remains open. Static derivation only; no experiments, executable mathematical tests, Git operations or archive edits were used.

## 5. Forcing a glue around one prescribed vector

There is an exact check on one natural attempt to force acceptance. Keep the ORIGINAL selfdual Lambda and prescribe w in Lambda with norm t a unit modulo N. Let S be its discriminant Gram in a written native residue basis. To construct a maximal partial glue in which w is radical at N, the native isotropic summand U must satisfy

    U subset w^perp in (Lambda/(N,theta)Lambda,S).

Indeed h(w,L) is native-integral precisely when h(w,u)/theta is integral for every gluing vector u. The orthogonal complement of w in S has even rank 2r. Its determinant is det S/t times the square of the determinant of a written basis completion. It is fully metabolic exactly when (-1)^r det S/t is a square modulo N. More precisely, the operations are equivalent with explicit certificates: a supplied unit root of that discriminant prices the successive hyperbolic splits and final binary split; conversely a supplied full free isotropic summand and its hyperbolic completion give that root by the determinant of the completion. All changes of basis and their unit determinants are retained. The known helper places may be completed separately, so the assertion needs unit norm only at N.

Let gamma_Lambda be the determinant of the original residue-lift basis in the held K-coordinate system. It is a native unit and

    det S = (Re gamma_Lambda)^2 / Norm D mod N.

For even r, a root z of det S/t therefore yields R0=Re gamma_Lambda/(t z), with R0^2 t=Norm D. Conversely such an R0 gives the required z by the same formula. Thus forcing this glue around this prescribed vector needs exactly the scalar certificate sought in (1); the final binary step does not supply it for free.

Finally any vector radical in ANY maximal partial glue is already in the original Lambda locally at N. Radical membership means h(w,L) is native-integral, so h(w,Lambda) is integral, and selfduality of Lambda implies w belongs to Lambda there. Consequently a short output lying outside original Lambda at a native place cannot be made radical merely by choosing another maximal partial glue around the same vector. These are exact statements about that forcing operation. They do not bound the probability of the original short-vector source, or exclude a different acquired selector.

## 6. A census for the literal independent-line input

ROOT supplied the following additional actual-law test. It is separate from the branch theorem, which is valid for every written input. Here require the ORIGINAL metric and module to be literally

    Lambda = direct-sum_(i=1)^k C_i,
    h(x,x) = sum_i Norm(x_i)/Norm(C_i),

where, conditional on the original primitive paired label, the C_i are independent Haar classes in G^2, represented by their canonical public ideals. Choose k congruent to 1 modulo 4 by taking that many independent rows. No principal padding, metric reset, replacement original bank, or conditioning on a later successful label is included in this census.

Let T>=1 and assume every prime divisor of N exceeds 34^2 T. This is an analysis hypothesis, not an uncharged verification step. It holds on balanced semiprimes for T=exp(O(sqrt(log N))) when N is sufficiently large. Consider the existence of ANY nonzero integral vector w of norm at most T, radical at N, in ANY maximal partial glue of this fixed Lambda. Section 5 gives w in Lambda locally at N, and every such glue is contained in theta^(-1)Lambda. Hence c w belongs to Lambda globally, where c=n/N is 2 or 34: the remaining denominators occur only at the helpers and c/theta=-theta/N is integral there.

Some coordinate alpha=(c w)_i is nonzero and belongs to C_i. The ideal

    B=(alpha) C_i^(-1)

is an integral invertible ideal in class C_i^(-1), with Norm B<=c^2 T. By roughness, these norms avoid every unknown conductor prime. The number of quadratic ideals of each such norm a is at most tau(a), including the known maximal ramified helpers. Therefore the number of possible classes containing one of these ideals is at most

    sum_(a<=34^2 T) tau(a) = O(T log(2T)).

For one fixed label, union over the original independent rows bounds the existence probability by O(k T log(2T)/|G^2|). It is unnecessary to count vectors, glues, LLL calls or choices of rational norm-one solutions. Every such accepted output implies this event on the ORIGINAL class list.

For the original primitive paired labels at 2N and 34N, write h_j=|G_j| and H=h_1+h_2. Their exact weights are h_j/H. The effective paired shell bound and primitive-retention inequality give H>=sqrt(N)/polylog(N), while |G_1[2]|=2^omega(N) and |G_2[2]|=2^(omega(N)+1). The original-label average thus gives

    Pr(exists such a short radical vector)
      <= k T log(2T) 2^omega(N) polylog(N) / sqrt(N). (4)

These are the same explicitly priced paired-count inputs used in the final section of the [native pairing compiler](/tmp/pr4-pairing-and-incidence-aware-native-carrier-relations-discussion.md). No lower bound for an individual class number is used. Put Q_N=(log N)^(1/4)(log log N)^(3/4). At k=exp(O(Q_N)) and T=exp(O(sqrt(log N))), the right side is N^(-1/2+o(1)). The statement includes the norm-one branch whose actual integral denominator vector satisfies q^2<=T, and permits arbitrary public adaptive vector and glue choices with this original metric. It does not bound earlier factor exits, or condition the class law on their absence.

Principal padding in Section 1 is valid for the algebraic reader but does not inherit (4): a short vector might lie entirely in known summands. If such padding is present, the same argument bounds only accepted vectors with at least one nonzero coordinate in the independent random rows. The known-summand case and other metric/module source laws remain outside this census. Thus (4) scopes this literal source; it is neither a factoring lower bound nor a claim about every way to acquire the tested radical branch.
