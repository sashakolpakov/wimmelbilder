# Higher residues from dyadic inverse orbits, with the boundary charged

The symmetry of a dyadic inverse graph supplies more than parity on a measurable family: counts modulo a small power of two, and a verified point whenever that residue is nonzero. This removes odd-root acquisition from that finite receiver. The additional boundary parameter, however, is maximal on the original small-factor domains for every rotation of the required order. The all-input quarter-exponent factorization target remains unproved.

## The aligned graph and its group action

Let R=2^L, with L sufficiently large to allow the orders below, and let T be odd. Let I,J denote the odd residues in two canonical integer intervals. All set products are taken modulo R with canonical representatives. Fix an odd multiplier g and put

`t=T g^(-1) mod R`, `d_g=|J symmetric_difference gI|`.

Reference solutions in I x gI correspond bijectively to

`S={(x,z): x,z in I, xz=t mod R}`.

To compute counts modulo 2^a, put q=2^(a-1). For a>=2 assume q<=R/4 and choose an odd unit u of exact order q. Such a unit is explicit: u=1+R/q works in this range. Its order can also be checked by modular squaring. For a=1 set u=1, so delta_u=0 and the construction is the original swap calculation. Small L is handled directly.

On the full graph xz=t, use

`tau(x,z)=(ux,u^(-1)z)`, `sigma(x,z)=(z,x)`.

These generate the dihedral action with q rotations. Rotations act freely: u^j x=x and x odd imply u^j=1. Hence every full orbit has size q or 2q. A size-q orbit has a reflection stabilizer at every point; a size-2q orbit has none. Consequently its cardinality modulo 2q equals the total number of its reflection-fixed points. For q=1 this is the familiar singleton/two-cycle identity.

The q reflections tau^j sigma have fixed equations

`x^2=t u^j mod R`, `z=t x^(-1) mod R`.

Each odd target has at most four roots for L>=3. Roots are acquired by testing both lifts at successive binary precisions; there are at most eight candidate tests at a step. The lower precisions are direct. Thus all reflection-fixed points can be listed in q poly(L) bit work. Count multiplicity over reflections; freeness of rotations ensures that a point cannot be fixed by two different reflections.

## Exact correction of partial orbits

Put `delta_u=|I symmetric_difference uI|`. The reference set S is invariant under sigma. Therefore a partial dihedral orbit must meet its rotation boundary: otherwise membership would be invariant under both generators.

The symmetric difference of S and tau S is contained in graph points whose first coordinate lies in `I symmetric_difference uI`, or whose second coordinate lies in `I symmetric_difference u^(-1)I`. Each of these coordinate sets has delta_u elements. Each coordinate determines its unique partner on the inverse graph.

These defects are explicitly listable. In odd-coordinate space x=2i+1, multiplication by u is the affine map `i -> ui+(u-1)/2 mod R/2`. Intersections of its image interval with a coordinate prefix are differences of two ordinary Euclidean floor sums. Prefix counts of the symmetric difference permit binary subdivision listing in O((1+delta_u)L) polynomial-cost operations. The numerical modulus is not scanned.

Store all previously listed reflection-fixed points in a lookup set. For each resulting seed, enumerate its at most 2q orbit points and deduplicate complete orbits by their canonical minimum pair. Count reflection marks by set membership while traversing an orbit, without looping through all q reflections again. Start with the number of all reflection-fixed points that lie in S. For every enumerated orbit O, add

`|O intersect S| - sum_(j<q) |Fix(tau^j sigma) intersect O intersect S|`.

Every unenumerated orbit is wholly inside or wholly outside S, so the complete-orbit identity proves the corrected value is exactly |S| modulo 2q. The bit work is

`O(q(1+delta_u) poly(L))`.

This is an exact finite algorithm, not an assumption that the boundary is small. Its explicitly charged orbit enumeration is the reason a small boundary matters.

## Unequal windows, alignment discovery, and direct witnesses

For the actual rectangle I x J, add one for each y in `J\gI` whose inverse partner `[T/y]_R` is in I, and subtract one for each such y in `gI\J`. This computes the actual count modulo 2q with additional d_g poly(L) work.

An alignment need not be supplied. Write H=R/2 and h=|J| in odd-coordinate space. Translation by the slope g moves gI by one progression step, changing at most two addresses. If d_g<=D, then

`2 min(||g||_H,h,H-h)=|J symmetric_difference (J+g)| <=2D+2`.

When both h and H-h exceed D+1, the centered slope has size at most D+1. Test all O(D+1) odd slopes and both lifts modulo R; affine floor sums evaluate each full discrepancy. If J or its complement is shorter, scan that side directly. A complement scan uses the exact full-row count |I| minus the excluded partners, and can recover a remaining point by sorting excluded input coordinates. Doubling D from 0,1,2,4,... therefore finds either a direct exact calculation or an alignment with cost O((1+d_*)poly(L)), where `d_*=min_g d_g`. This argument also prices the defect listing. Empty sets and the smallest moduli are direct cases.

A nonzero count residue also gives a verified point without assuming inexpensive child intervals. Test the reflection-fixed points and the enumerated boundary orbits. For each removed reference solution with y in `gI\J`, enumerate its dihedral orbit in (x,z) coordinates and test the corresponding actual points (x,gz). Test added solutions from `J\gI` directly. All remaining unexamined actual reference orbits are complete of size 2q, while every size-q orbit has reflection-fixed points. Hence if the actual count is nonzero modulo 2q, some tested actual point exists. The safe total count-and-witness bound is

`O(q(1+delta_u+d_*) poly(L))`.

No guarantee is made to detect every occupied rectangle with zero residue. The construction is a higher-residue extension of the companion's [near-aligned parity supplier](../parity-of-inverse-rectangles-near-multiplicative-translates.md); the proof above states the needed operations independently.

## The boundary on the actual small-factor domain

The apparent freedom to choose u does not reduce this boundary on the relevant low positive addresses. Let u have exact order q=2^h>=2 modulo R, with q<=R/4, and put H=R/q. Then

`u=+1 or -1 mod H`.

Indeed one of v2(u-1),v2(u+1) is one. The elementary repeated-squaring valuation identity

`v2(u^(2^h)-1)=v2(u-1)+v2(u+1)+h-1`

forces the other valuation to be at least L-h. For h>=2 exact order makes it exactly L-h; the inequality suffices when h=1 and covers all three nonidentity order-two units. The representative u=1 is excluded by the order assumption.

Let A be ANY subset of positive odd addresses at most X, with 2X<H. If y=[ux]_R belongs to A with x in A, the positive congruence gives y=x, which contradicts u!=1 because x is a unit. The negative congruence would require 0<x+y<H to be divisible by H. Thus

`A intersect uA is empty`, and `|A symmetric_difference uA|=2|A|`.

Equality 2X=H is also safe: H>=4 is a power of two, so X=H/2 is even and odd addresses are actually at most X-1. The claim therefore holds for all sufficiently large N, every polynomial-size q, and every subset of the original factor domain `2<=x<=sqrt(N)` when R=2^bitlen(N)>N.

It survives the odd-residue changes of variables used in parity isolation. For any odd v,

`vA intersect u(vA)=v(A intersect uA)`.

Restricting A to a residue class before scaling, and splitting the scaled image at a canonical wrap, cannot create an intersection. The resulting boundary is twice the cardinality of the selected set: restriction can reduce that cardinality, while scaling cannot improve its relative boundary. The cyclic shift in the written parameterization of x=r+mv is the expression of a genuine multiplicative scaling of the selected physical addresses; it is not an unrelated free additive relocation.

Thus searching over order-q units, or using these legitimate residue scalings, cannot make the explicit rotation boundary small. This is an obstruction to the stated boundary-enumeration invoice, not a lower bound on every counting algorithm.

## Alignment itself cannot shorten an original tight factor interval

There is a separate bound for the multiplicative alignment parameter, including balanced boxes. Suppose `3<=a<=b<=sqrt(N)`, `I=[a,b]`, and `J=[ceil(N/b),floor(N/a)]`. Let n and h be their odd-address cardinalities and let D=d_*. Then

`n < 16(1+D)`.

For a proof by contradiction, assume `n>=16(D+1)`. In particular n>=16, N>=1024, and `n<=sqrt(N)/2`. Since discrepancy is at least the cardinality difference, `n-D<=h<=n+D`. These bounds give `D+1<min(h,H-h)` for H=R/2, and `(D+1)(n-1)<=n^2/16<=N/64<H`. The discovery argument restricts the centered odd slope s to `|s|<=D+1`.

Its n-term progression wraps at most once. If |s|>=3, each of the at most two nonwrapped pieces intersects a canonical h-point interval in at most `ceil(h/|s|)` points. Consequently

`D >= |J\gI| >= h-2 ceil(h/3) >= (h-4)/3`.

But `h>=n-D>=15D+16`, making the last expression strictly greater than D. The only slopes left are +1 and -1 modulo H, with lifts `1,R-1,H+1,H-1` modulo R. The last three send the positive input interval above N/3: their images are respectively R-I, H+I, H-I, and `H-sqrt(N)>N/3` because N>36. The output interval is at most N/a<=N/3. Those three images are therefore disjoint from J, contradicting D small. For g=1, I and J have at most the common point sqrt(N). Hence `D>=n+h-2>=2n-D-2`, which forces D>=n-1, another contradiction.

Thus the discrepancy invoice on each original tight box is never asymptotically smaller than listing its input interval. For a disjoint cover of all odd candidates in `[3,sqrt(N)]`, summing `1+d_*` is Omega(sqrt(N)). This bounds that complete-cover parameter invoice, not the time of every algorithm: selective skipping, early verified witnesses, genuinely different transformations, and different aggregates are not ruled out.

The standard one-sided odd-residue isolation transform does not improve this invoice. Restrict x to one class modulo an odd m>=3, and write X=[x/m]_R, with the transformed target T/m. Each canonical wrap piece contains n' odd input addresses coming from an original progression of spacing 2m. If w=b-a, then `n'<=w/(2m)+1`. The unchanged odd output interval has `h>=(N/a-N/b)/2-1>=w/2-1`, since ab<=N. Thus `h>=m(n'-1)-1`. For every bijective reference image of that piece, not just a multiplicative image, its discrepancy D obeys

`D>=h-n'>=(m-1)n'-m-1>=2n'-4`.

The last inequality uses n'>=1; an empty piece is immediate. Consequently the best discrepancy parameter of every required shifted piece is also enumeration-scale relative to that piece's input size. This is a cardinality statement, not a claim that the transformed interval query has no other algorithm. It does not silently supply arbitrary low-bit-cell or nonlinear transformed readers.

## Why this is not an odd-modulus canonical-moment source

Swap alone gives the exact aligned count `F+2A`, where F counts fixed points and A counts unordered nonfixed pairs. Modulo 2^a this leaves A modulo 2^(a-1); the dihedral calculation pays for that further information through its additional boundary.

For canonical integer products, even the two swapped weights need not agree. With x,z canonical,

`x[gz]_R-z[gx]_R = R (z floor(gx/R)-x floor(gz/R))`.

An aligned mixed moment is its diagonal contribution plus the sums `x[gz]_R+z[gx]_R` over unordered pairs. These contributions do not in general disappear modulo a small odd output modulus. Powers-of-two orbit cardinalities are units in that ring, and the canonical wrap terms cannot be discarded. More generally, bijections of odd addresses preserving every low-bit congruence form a subgroup of the automorphism group of a finite binary prefix tree, a 2-group. Its orbit cardinalities alone cannot vanish modulo an odd m>1. This says nothing against other cancellations, weights, or noncongruence-preserving actions.

## Consequence for the quarter target

The [least-prime-band argument](small-residue-moments-for-exact-factor-rectangles.md) supplies a nonempty full-resolution factor box with between one and L exact pairs. For the present full modulus R>N, the tight boxes admit only the integer product N. Choosing `2^a>L` with `2^a=O(L)` would therefore make some box nonzero and allow the direct witness calculation above. This handles even counts without bisection or a common-multiplicity division.

But q=2^(a-1) is then polynomial in L, and the preceding theorem gives delta_u=2|I| on every original input interval. The proposed source is consequently charged for its full input-address boundary. No uniform `exp(O(Q_N))` invoice follows. The remaining alternative source is the canonical joint moment modulo a small odd modulus, or a genuinely different exact contraction; neither is supplied by this orbit argument.

The repository also already pays complete internal carry composition, not merely isolated low-column identities: [carry-state-compiler-path](../wimmelbilder/notes/carry-state-compiler-path.md#5-a-closed-carry-transfer-family-and-its-exact-limitation) gives `M_(k,w)(a;A,S)=[0<=A,S<a][2^k S+w=A mod a]`, where w is the public digit word. For a fixed odd a the end state is the unique canonical residue `2^(-k)(A-w) mod a`, which proves exact composition without enumerating a state table. At its endpoints the remaining predicate is a|N together with the retained state and factor-length ranges. The final sum over live a, with required ranges and pins, is still unpriced. A compact all-length carry message is therefore real progress but is not that missing aggregate.

All arguments here are algebraic. No arithmetic target runs or factoring fixtures were used. The theorem prices an actual finite arithmetic source and identifies its limitation; complete all-input classical `L_N[1/4,O(1)]` factorization remains the objective, not an achieved result.
