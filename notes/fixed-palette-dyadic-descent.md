# Fixed-palette positive dependence by exact dyadic descent

This is a new scheduling rule for the acquired full-word reset, not a
claim about the distribution of the sign-only streaming source. It gives
a polynomial number of calls while the coordinate basis stays fixed.
It uses finite rational arithmetic and a final exact positive-cone test;
no ellipsoid implementation or real-number precision oracle is needed.

## 1. Actual oracle contract

Fix a current palette of r>=1 oriented opaque coordinates. Every retained
column f is integral, is the complete divisor column of an acquired
totally positive norm-one element with strictly positive phase, and obeys

    ||f||_infinity <= B,                 B>=1 an integer.

The native full-word source has B=L(1+2e)=O(n^2). Its proof applies to
ANY nonzero rational query y: it does not require that y already
separate the old columns. On a living call without a basis change it gives

    y dot f <= -(2e-L)||y||_1 <= -||y||_1.            (1)

A call can instead return a proper factor or report genuinely new
support/an actual old-atom refinement. In the latter case retain the
row, injectively rebase every old row and restart this fixed-basis
procedure. No old primal vector is confused with the source's dual
extension during that change. Arbitrary relabelling is not a restart:
keep names and reference orientations unless a real refinement requires
their recorded substitution.

The coefficient bound B remains valid for historical full-word columns
after later refinements: each old source block had norm <=8sqrt(D), so
its daughter multiplicities sum to <L; the old primitive child has the
same norm bound. Thus the source contribution is bounded by 2eL and
the child contribution by L in each current coordinate. If other initial
rows are supplied, their actual rebased coefficient bound must be
included in B. The finite theorem below is polynomial in NUMERICAL B;
the native instantiation uses B=O(n^2).

## 2. A separator bound independent of the number of columns

For any finite set of integer columns f_i in [-B,B]^r with
0 outside their convex hull, there is a rational y with

    y dot f_i >= 1 for every i,
    ||y||_infinity <= M0 := (rB)^r.                 (2)

Here is the elementary bound. Strict separation of the compact convex
hull from 0 gives feasibility of F^T y>=1 after scaling. Let d be the
rank of F and choose d coordinate rows spanning its row space. One may
set the other y coordinates to zero without changing any pairings.
The resulting feasible polyhedron has no line, since its constraint
matrix has full column rank. It has a vertex: if tight normals do not
span, move along a vector orthogonal to them until a new normal becomes
tight. At least one direction has a finite endpoint, or that vector
would be orthogonal to every constraint. Repeat at most d times.

At a vertex, d independent integer constraints have right side 1.
Cramer's rule gives a nonzero integer denominator and numerator bounded
by d! B^(d-1). This is at most M0. The case d=0 with nonempty columns
already has a zero column and does not satisfy the assumed separation.
This proof charges no list of all possible columns.

Consequently every convex combination z of those columns satisfies

    ||z||_2 >= 1/(r M0).                            (3)

Indeed y dot z>=1 and ||y||_2<=r M0. Define the rational target

    d0 := 1/(2r M0).

Producing an acquired convex combination with ||z||_2<d0 therefore
certifies that 0 is in the convex hull of the ACTUAL finite table.
An exact rational LP Fw=0, w>=0, sum w=1 then supplies a certificate;
clearing its denominators gives the actual positive integer word. This
final LP has only the acquired columns as input. The Cramer argument is
the usual bounded-vertex argument, also proved in the appendix of
[Gacs--Lovasz, STAN-CS-79-750](https://bitsavers.trailing-edge.com/pdf/stanford/Stanford_CS_TR_Collection_2025-12-12/PDF/1979/CS-TR-79-750.pdf).
No ellipsoid rounding statement from that reference is used here.

## 3. Exact rational line search and its fixed grid

Put M=rB, an integer upper bound on the Euclidean norm of any column
and any convex combination. Choose the least nonnegative integers p,h by

    2^p >= 8M^2/d0,     2^h >= M/d0,
    q := 2^-p.

They are computed by integer comparisons and have size
O(r log(2+rB)). No logarithm oracle is required. Start z at any acquired
column and retain its convex weights. If z=0, the current weights already
give a positive dependence. If 0<||z||_2<d0, use (2)--(3) and the final
LP. Otherwise query the source at y=z.

Suppose the call has no factor or basis change and returns f. Write

    a = ||z||_2^2 - z dot f,
    D0 = ||f-z||_2^2,
    eta = a/D0.

These are exactly computed rational numbers. By (1), z dot f<0,
a>0 and D0-a=||f||_2^2-z dot f>0. Thus 0<eta<1. Also

    a >= ||z||_2,
    D0 <= 4M^2,
    eta >= ||z||_2/(4M^2) >= d0/(4M^2) >= 2q.

Set

    eta_hat = q floor(eta/q),
    z_new = (1-eta_hat)z + eta_hat f.                (4)

Then eta/2<=eta_hat<=eta<1. All weights remain nonnegative and sum
to one. No square root is computed: norms are compared through their
rational squares, and every operation in (4) is rational.

Let t=eta_hat/eta in [1/2,1]. The exact norm identity gives

    ||z_new||_2^2
      = ||z||_2^2 - (2t-t^2) a^2/D0
      <= (1-1/(8M^2)) ||z||_2^2.                   (5)

Here 2t-t^2>=1/2, a^2>=||z||_2^2, and D0<=4M^2.
The factor is strictly between zero and one because M>=1.

## 4. Explicit finite call count and bit cost

Let Q=8M^2. The elementary binomial/Bernoulli inequality gives
(1-1/Q)^Q<1/2. Therefore after at most

    T_fixed := 2(h+1)Q = 16M^2(h+1)                (6)

successful unchanged-basis updates, (5) would put ||z||_2^2 below d0^2.
The algorithm stops as soon as that occurs, or earlier on a factor,
an exact zero convex combination, or a basis change. Thus it makes a
polynomial number of source calls in r and numerical B. For native
B=O(n^2), this is polynomial in r,n. The extra call that first reports
a basis change is charged separately.

The rounding is essential to the bit invoice. After j updates every
convex weight has denominator dividing 2^(pj), with numerator of at
most pj+1 bits. The current z has the same denominator and numerators
of O(pj+log(2+M)) bits. Exact eta and its floor have polynomial bit
height in that quantity and the written column. A vector of all convex
weights is maintained explicitly, so the convex-hull claim is auditable.
No exponentially growing exact line-search denominator is retained.

The final exact LP has the current finite table only. Its coefficient
bits, basic certificate bits, and run time are polynomial in that table.
The inherited positive-phase cochains then give a nontrivial totally
positive unit. Compact exponent heights and the BIT LENGTH of a known
upper bound on its phase are polynomial in the paid certificate size;
the numerical phase itself may be exponential in the binary weights.
The logarithmic halving-reader depth is therefore polynomial. The [phase-halving unit readout](compact-quadratic-unit-phase-readout.md)
factors N on a good helper field; this note does not acquire that helper
condition or replace its joint probability invoice.

For an initially empty column table, the known split ideal above 2
supplies a nonzero query coordinate. Make one full-word call at that
coordinate; a factor succeeds, and otherwise its row initializes z
after recording any basis change. A zero acquired column would already
be a unit certificate. Thereafter every oracle query used above is
nonzero. No feasibility assumption on an old strict dual is required.

## 5. Composition with actual support discovery

If a run undergoes C genuine basis changes and all its palettes have
size at most r_max, restarting gives at most

    1 + (C+1)(T_fixed(r_max,B)+1)

source calls before a factor or positive unit certificate. The scalar
and phase predicates on each row are unchanged by rebasing. Stored
columns, convex weights and source words have polynomial written cost
in this bound and the original input. This is an explicit fixed-palette
alternative to a separation-oracle ellipsoid argument.

The independently checked [saturation-before-refinement invoice](birth-sensitive-gcd-free-amortization.md) bounds C by initial support mass plus actual newly born support mass, rather than by the number of output rows. The [dynamic composition](dyadic-birth-budget-composition.md) combines the two results. This note proves the fixed-basis call count and the displayed composition for a supplied bound C.

No upper bound on new-support mass, its probability, or the all-input
factoring exponent follows from (6). The query policy y=z also differs
from the sign-only streaming policy; no distributional estimate for
one policy is transferred to the other.
