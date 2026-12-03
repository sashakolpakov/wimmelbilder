# An acquired forced-cofactor reset and its exact determinant price

This note gives an actual factor-free construction retaining a prescribed old ideal factor. It quantifies the new residual and the cost of keeping the old total norm cap. It does not assert a frequency of residual support reuse or an all-input rate. No new sample, numerical experiment, or norm factorization is used.

## 1. Written inputs and the constrained lattice

Let D=cN be squarefree and congruent to 1 modulo 8. Use the explicit maximal order B=Z[(1+sqrt(D))/2], its scalar map omega->1/2 modulo N, and B^*=O^* for O=Z[sqrt(D)]. The known numerical helper c has the existing polynomial size bound. Assume N>64c; otherwise trial division through 8sqrt(c) is charged.

Let Q and A be acquired integral invertible B-ideals with

    Nm(Q)=a,  Nm(A)=b,  gcd(ab,N)=1.

Their exact HNFs are supplied. A is built from known old oriented ideal support; its orientation, exponents and any rational content are recorded. Its norm need not be square modulo N. The HNF of A is part of the written input in the direct construction below; polynomial work in log b is charged.

To force the child (lambda)Q^2 to contain A as an IDEAL FACTOR, impose

    lambda in L=A Q^-2.                             (1)

Equivalently (lambda)Q^2 is contained in A. The constrained lattice has

    Nm(L)=b/a^2,
    embedding covolume(L)=sqrt(D)b/a^2.             (2)

These identities use the maximal-order discriminant D. In the original written order the covolume would instead have the factor 2; the conservative constants below cover that convention as well. Since A is integral, L is contained in Q^-2=bar(Q)^2/a^2, so a denominator a^2 suffices for every element of L. No factorization of a or b is needed.

At any directly written signed phase T, exact two-dimensional reduction in the weighted embedding metric supplies nonzero lambda in L with the same conservative bound as the acquired reset:

    Q_T(lambda)<=16sqrt(D)b/a^2,
    |Nm(lambda)|<=8sqrt(D)b/a^2.                    (3)

The actual residual ideal

    R_0=(lambda)Q^2 A^-1                           (4)

is integral, with 1<=Nm(R_0)<=8sqrt(D)<N. Test its norm against N. Every nonunit gcd is therefore proper. This is the bounded gate; the possibly much larger total child norm b Nm(R_0) is not used as a substitute.

## 2. Preserve the prescribed factor through content normalization

Divide the rational lattice content t of R_0, not the content of the total child A R_0. Put

    R=R_0/t,   lambda'=lambda/t.

Then t^2 divides Nm(R_0), t is an N-unit on the living branch, R is primitive integral, and

    (lambda')Q^2=A R,
    Nm(R)<=8sqrt(D).                               (5)

Thus A is retained exactly, even if A and R share support or A has large rational content. Integrality of R also verifies lambda' in A Q^-2. Known local support may subsequently be stripped from R; its remaining rough norm is no larger. All new support is confined to this ordinary bounded ideal R, whose HNF has O(log D) bits. Gcd-free oriented refinement can compare it with old support without factoring its norm.

The construction has paid for A through the lattice determinant. It has not asserted that the total child stays below 8sqrt(D): its norm is b Nm(R), bounded by 8b sqrt(D).

## 3. A legal public row retaining the old numerical cofactor

Define

    beta=a lambda',
    f=Nm(beta)=sigma b Nm(R),  sigma in {+1,-1}.     (6)

This is a supplied field element with legal N-unit denominator. Its public scalar satisfies phi(beta)^2=f modulo N. The norm label retains the known cofactor b; no modular square root of b is required. Dividing the label by b and claiming a root of sigma Nm(R) would require an additional root and is not done here.

Its exact principal ideal is

    (beta)=(a) A Q^-2 R.

The totally positive norm-one element theta=beta^2/|f| therefore has

    (theta)=(A/bar(A))(R/bar(R))(Q/bar(Q))^-2,
    phi(theta)=sigma.                              (7)

In the fully refined oriented split coordinates, its column is exactly

    E(A)+E(R)-2E(Q).                               (8)

All ramified factors cancel in the quotient with the conjugate. Rational content contributes no oriented difference. Refining an old atom requires rewriting its old columns and recorded A word by the actual exponent/orientation map; a newly exposed daughter of an old atom is not treated as unrelated support.

This row uses the actual acquired field element and ideal identity. Its scalar is global, so nontrivial-unit readout remains the established paid step. No old call winding is relabeled as a new independent tag.

## 4. Positive phase costs no extra factor b

Rational positive scalings do not change phase. From (3),

    Q_T(beta)<=16b sqrt(D)/t^2,
    |Nm(beta)|=b Nm(R)>=b.

Consequently

    |s(beta)-T|<=2+(1/4)log_2D.                     (9)

The factor b cancels in the metric-to-norm ratio. With n=1+ceil(log_2 D) and T=n+4, this is an acquired deterministic positive-phase beta and theta has first embedding greater than 1. No probabilistic phase-admission assertion is used. Direct metric coefficients and the short multiplier have polynomial bit length in n+log a+log b, since T=O(n).

The old-support retainer therefore gives an actual positive column (8) with a bounded new residual. A large A changes the old part of that column and the full norm label; it does not enlarge the guaranteed residual cap.

## 5. Quarter-budget invoice and the precise residual limitation

All HNF products/inverses, reduction, residual-content division, scalar updates, known-support divisions and oriented refinement cost polynomial work in the written input and n. All rejected residual norm gates are charged. If A is the product of a paid list of old ideals with total expanded exponent-weighted log norms at most B_old, its HNF and norm have O(B_old) bits and this construction costs polynomial work in n+B_old. Retaining a product of a quarter-size old pool therefore preserves that exponent. Its numerical norm may be enormous; its actual written bit size is the charged quantity.

The direct version does not replace log b by the binary length of an arbitrary unexpanded exponent. A compact huge ideal word must first be handled by a separately acquired word-reduction contract with its actual principal cochain. It is not a free HNF or principalizer oracle.

For example, if an actual reduction has supplied A'=(rho)A, then using lambda=mu/rho with mu in A'Q^-2 leaves the same residual R=(mu)Q^2/A'. Compensating the phase of rho requires a genuinely acquired phase worker near T+s(rho), with all precision and cochain gates paid. This is an exact composition rule, not an assumption that arbitrary rho has been supplied. The direct written-HNF theorem above already suffices for products of the paid old table.

Under a desired old TOTAL child cap Y=Ksqrt(D), retention of A would require

    Nm(R)<=Ksqrt(D)/b.                              (10)

The two-dimensional determinant bound (3) instead guarantees only Nm(R)<=8sqrt(D). It pays the b-fold constraint by increasing the total norm budget by b. Achieving (10) for large b needs a further small-norm vector, arithmetic witness, or source law; it is not provided by imposing ideal divisibility. This is a statement about the derived guarantee, not an impossibility assertion.

Thus the new unknown part has the familiar half-input-scale bound (about one-half log N bits for polynomial c), and can be much smaller than the full retained label. No additional contraction below the fixed sqrt(D) residual scale is proved. No integer factoring call on that residual is hidden in the construction.

## 6. Relation to the acquired power move

For A=bar(Q)^(2e-2), write lambda=a^(2e-2) mu. The constraint becomes mu in Q^-2e, and R=(mu)Q^2e. The element beta here differs from the existing square-power reset element a^e mu by the known positive rational factor a^(e-1). Their theta elements are identical. This special retainer is precisely the already acquired higher-power source, not a separate frequency gain.

The general construction allows a prescribed product of several old ideals and makes its retained support and determinant cost explicit. It controls where new support can appear. It does not ensure that the new residual overlaps old support, that atom births stop, or that the resulting positive columns produce a useful circulation within the desired budget.
