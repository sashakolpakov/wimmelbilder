# Correlated private squares and an acquired positive native glue

This LOCAL static note supplies a correlated private-input law, realizes its public relation in actual positive selfdual ideal metrics, and computes the correction that remains. It continues the [common-padding reader](/tmp/common-principal-padding-kernels-and-native-determinant-ratios-discussion.md) and the [odd-period coupling](/tmp/odd-period-couplings-of-native-padding-lines-and-the-torus-ladder-discussion.md). The construction below uses no period finder. Its output does not yet eliminate the original determinant's correction. ROOT proposed checking the additive relation after recording the metric; the ramified-sector co-reader independently checked the private signs and the multi-input path in Section 5.

## 1. A correlated public pair with independent private signs

Preprocess factors 2, 3, 5 and 17, and exact prime powers, as in the native receiver. Let the remaining N be odd and coprime to 510. All exponents in N are retained. Sample a private uniform unit u modulo N and put

    r_+=(u+u^(-1))/2,       r_-=(u-u^(-1))/2.

Require both r_+ and r_- to be units. A proper gcd may be returned as a factor; to describe the completed output law, simply reject every nonunit. Publish only

    a=r_+^2,       b=r_-^2,       a-b=1 mod N.                    (1)

This rejection is paid. At each p dividing N, the excluded units satisfy u^2=1 or u^2=-1, so there are at most four excluded residue classes among p-1. For p at least seven the product of the local acceptance probabilities has inverse bounded by a fixed power of 1+log N. One may compare each factor to a fixed power of 1-1/p; the finitely many smallest primes only change an absolute constant. The uniform-unit sampling itself has polynomial expected rejection cost. These estimates also hold at prime powers because the restrictions depend only on reduction modulo p.

For every fixed attainable public pair (a,b), ALL choices of unit roots s^2=a and t^2=b have the same conditional probability. Indeed

    u=s+t,       u^(-1)=s-t

is a bijection between these choices and the private u values producing (a,b), since (s+t)(s-t)=a-b=1. Consequently the CRT signs of r_+ and r_- are independent and uniform, conditional on (a,b). This includes arbitrary odd prime powers. The public numbers a,b are correlated; their roots' conditional signs are nevertheless independent.

Every subsequent choice in this note uses only the public pair, a held native label and fresh public randomness. It does not consult u or either retained private root. Thus the same conditional sign statement holds after the ENTIRE public transcript. In particular, a later public square root of ab can be compared with the private product r_+r_-; when N has at least two distinct prime factors, the standard gcd comparison succeeds with probability at least one half. A relation with even incidence in both original roots gives no such conclusion.

## 2. Actual public carriers, with a separate label invoice

Select the native label n=2N or 34N by the ORIGINAL paid primitive paired sampler, independently of the private u. Write K=Q(theta), theta^2=-n, and O=Z[theta]. Use the J-only part of [the written-unit genus supplier](/tmp/native-genus-lifts-of-written-units-and-factored-norm-intertwiners-discussion.md). It takes each supplied public unit itself, without its hidden local signs or a modular square root.

For a,b,-1 it returns integral invertible good ideals J_a,J_b,J_0 of known one-prime or two-prime norms

    m_a=Norm J_a=a,       m_b=Norm J_b=b,
    h=Norm J_0=-1 mod N.                                         (2)

Equalities in (2) are CONGRUENCES modulo N. The positive integers m_a,m_b,h have written factorizations and O(log N) bits, but are not asserted to be numerically small. Choose the known helper residues in the supplier's permitted favorable completions. The 17 coordinate may be prescribed for this J-only output; its fair randomization was needed for a different, genus-only uniformity assertion. The source's two-arm exceptional-character estimate is uniform in the requested public residues. Its expected work is polynomial when averaged over the original paired label. These three calls add their costs; there is no multiplied success rejection and no free conditioning on an arbitrary rare label.

The primary version here retains these UNTWISTED carriers and their actual accepted source law. It makes no assertion that their classes are independent Haar classes or that their accepted norms are independent uniform integers. This is the version in which the public relation (1) might affect subsequent geometry.

An optional version replaces each J by

    B=J I/bar(I),

with a fresh independently acquired Haar class I at the SAME held label. Its fractional norm remains exactly Norm J. The matched-label renewal invoice is the one in the cited source. Conditional on the public a,b and the helper completions, these independently twisted classes are Haar in their specified genus fibers; in particular they are Haar in the square subgroup when every odd genus sign was completed positively. The private sign law is unchanged. This optional randomization is not used to infer a favorable vector law. In settings where it produces independent Haar original lines, the existing short-vector census applies again to nonpadding support.

Public ideal canonicalization or a public principal rescaling must retain its scalar and transport the norm root accordingly. None is performed using a private root. The scalar private-root receiver itself does not require a Haar class input.

## 3. A positive Hermitian realization with an explicit finite Witt basis

Form the actual positive selfdual projective Hermitian lattice

    Lambda=J_a direct-sum (J_0 J_b) direct-sum J_0,

putting the metric Norm(x)/Norm(I) on each ideal line I. Its literal determinant and norm are

    D=J_a J_b J_0^2,       Norm D=m_a m_b h^2.                    (3)

These metrics are positive over the real place. Their finite native reductions can have negative coefficients; no real indefinite metric is substituted.

The required native bases are acquired by the existing HNF/unit-pivot procedure. For an ideal I of norm c good at N, let gamma be its written local generator simultaneously at the native primes. In the gamma coordinate the metric is Norm(gamma)/c. Modulo N this is (Re gamma)^2/c. Both c and Re gamma are units there. Multiplying the residue basis vector by c/(Re gamma), and retaining this public change of basis, changes the coefficient to c modulo N. This uses no root of c. It applies equally to a fractional good representative after retaining its written rational scalars.

Thus Lambda has a written native residue basis with symmetric Gram

    S=diag(a,-b,-1) over R=Z/N.

The public relation (1) supplies the following explicit vectors:

    e=(1,1,1),       f=(1/2,1/2,-1/2),       y=(b,a,0).

They satisfy

    e^t S e=f^t S f=0,       e^t S f=1,
    e^t S y=f^t S y=0,       y^t S y=-ab.

Moreover det[e,f,y]=a-b=1. Hence this is an acquired determinant-one Witt basis, with

    [e,f,y]^t S [e,f,y]=H direct-sum [-ab],       H=[[0,1],[1,0]]. (4)

This is a successful use of the correlated relation after the positive metrics and the determinant were recorded. It requires no equality between the actual auxiliary integers m_a,m_b, such as consecutive primes, and no unpublished root of a or b.

## 4. The padding correction that remains

Append two principal identity-metric lines to Lambda, obtaining K-rank five. The paid unit modular norm solver supplies mu,nu with

    mu^2+nu^2=ab mod N.

In the summand [-ab] direct-sum I_2, (1,mu,nu) is primitive isotropic. Together with e from (4) it gives the actual rank-two partial glue; known helper places are completed separately and combined by CRT as in the partial-glue source.

On the two principal coordinates, its entire radical kernel is the line

    R(-nu,mu),

because the only remaining constraint is mu x+nu y=0 and mu^2+nu^2 is a unit. The norm on that line is ab times a square. Taking ordinary integer lifts of mu,nu gives a common positive integer

    t=mu_hat^2+nu_hat^2,       t=ab mod N.                         (5)

The [radical-Pfaffian reader](/tmp/radical-short-vectors-and-small-corrections-for-a-native-determinant-discussion.md) retains the original volume and gives a public certificate R_0^2 t=Norm D modulo N. Independently, the displayed construction already supplies h^2 t=Norm D by (2), (3) and (5). The explicit known square h^2 accounts for the J_0^2 occurrence. After this square is removed, the unresolved odd original word is precisely ab. This note supplies neither its square root nor a small-support replacement for it.

The integer t in (5) has O(log N) bits, but no logarithmic O(sqrt(log N)) height bound or quarter-cost factorization is asserted. One could instead use the already factored correction m_a m_b; that simply retains the full two original carrier supports. Repeating this construction on the SAME pair (a,b) repeats the same original incidence (1,1). Multiplying two identical incidences gives zero, not two fresh private rows. A genuinely different acquired root or a collision with a different original incidence would be additional input to the receiver, not a consequence of (4).

For a comparison that returns a different root of unity than the explicit certificate, the ordinary gcd test remains available. No probability of that event is inferred here. All finite norm solves, ideal products, recorded basis changes and gluing operations have polynomial additional bit cost under the stated carrier invoice.

## 5. A paid multi-input circle path, and its endpoint residual

There is also an actual correlated extension, proposed and checked by the ramified-sector co-reader. Start with a private uniform unit r_0. Independently at each step draw a uniform point (x_i,y_i) on x_i^2+y_i^2=1 with both coordinates units, and put

    r_(i+1)=r_i x_i,       t_i=r_i y_i.

Exact uniform circle sampling is the unit-algebra map U/bar(U) used in [the torus source](/tmp/odd-period-couplings-of-native-padding-lines-and-the-torus-ladder-discussion.md). At a prime at least seven, rejecting the four possible axis points has inverse-polynomial total cost. Publish only

    A_i=r_i^2,       B_i=t_i^2,       A_i-A_(i+1)=B_i.             (6)

Conditional on the entire public square list, ALL root signs of the distinct r_i and t_i remain independent uniform. Indeed any chosen roots determine uniquely x_i=r_(i+1)/r_i and y_i=t_i/r_i, hence uniquely the initial unit and every circle transition. All these source tuples have equal probability. This is a property of the actual source, not an independent-Haar assumption on its public squares.

Acquire public J-only carriers C_i,E_i with norms congruent to A_i,B_i, and reuse J_0. For each edge apply Sections 3–4 to the positive fractional ideal lines corresponding to

    J_a=C_i E_i^(-1),       J_b=C_(i+1) E_i^(-1).

Their residue norms a_i=A_i/B_i and b_i=A_(i+1)/B_i satisfy a_i-b_i=1. The literal edge determinant is

    D_i=C_i C_(i+1) E_i^(-2) J_0^2.

Multiplying a length-l path gives

    product D_i =
      C_0 C_l [ (product_(0<i<l) C_i)
                (product_(0<=i<l) E_i^(-1)) J_0^l ]^2.           (7)

The corresponding residue corrections satisfy the same endpoint identity:

    product(a_i b_i)
      =A_0 A_l [ product_(0<i<l) A_i / product_(0<=i<l) B_i ]^2.

Thus this concrete correlated sharing cancels all internal carrier supports together with all internal original incidences. It retains exactly the endpoint word A_0 A_l. A publicly acquired closure A_l=A_0, with the conditional independent endpoint signs still retained, would give the usual useful root comparison. This note gives no low-cost way to acquire that public closure. Defining the last private root to be the first one, or its known global negative, instead destroys that endpoint independence and cannot be counted as a new private row.

The correlated source, positive-metric isotropic direction, and exact path ledger are paid. Eliminating the endpoint residual with nonzero original incidence remains the substantive missing operation. No all-input quarter-budget success rate follows from the additive relations alone. Static mathematics only; no arithmetic experiments, executable mathematical tests, archive changes or Git operations were used.
