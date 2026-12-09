# Zero-axis glue and scaled four-square reconditioning

Publication manuscript, 9 December 2026. A supplied two-quaternion norm can be concentrated into one quaternion in polynomial expected bit work without its factorization. The zero coordinate thereby created need not be a unit summand of the transported integral lattice. We compute that lattice exactly in a relevant primitive case and price a scaled-four-square conditional with its numerical coefficient charged. No generic obstruction to other transports or factorization algorithms is asserted. No arithmetic experiment was used.

The dependencies are [Quaternion-preserving integralization](quaternion-preserving-integralization.md), 15476 bytes, SHA256 `fc1d3d946fd2a3804e008288c5bd327be3353bb5a6f2157a0234840ebdb5747a`; [the full four-square source](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md), 11557 bytes, SHA256 `75887683cb40a4185471ed506adf54e9790ba6aa2ad9267bd967da8582b1e053`; and [the constrained four-square source](small-modulus-four-square-completions-and-quaternionic-affine-shells.md), 16303 bytes, SHA256 `711d28d2a75d180b4d0751133785a734f21d950bbfca1db710b082576d12633c`.

## 1. A priced pointwise compression

Use right quaternion modules, <u,v>=sum conjugate(u_j)v_j, and Lipschitz coordinates O_L=Z+Zi+Zj+Zk. Supply a physical norm-N vector (a_0,U,x), with a_0,x in O_L, U integral, and N odd. Put

    T=|a_0|^2+|x|^2=N-|U|^2.

For T>0 draw q uniformly from the full four-square shell of T. Set v=(a_0,x) and xi=v q^(-1). Its norm is one and its denominator divides T. The factor-free quaternionic rank-two compiler makes xi physically integral, hence a unit in exactly one coordinate. A unit phase and permutation give a quaternion-unitary R with

    R xi=(0,1),       Rv=(0,q).                         (1)

All denominator primes lie in2T, even though T is unfactored. The work is polynomial in the written bit lengths, in expectation only because of the four-square draw. The physical output (0,U,q) is integral, and U is unchanged. There is no high-rank integralization call. Retain R and the old labels when recording the transported lattice.

If 0<T<N, gcd(T,N) is either one or a proper verified factor. In the former case R is integral and invertible at every prime of N and preserves the synchronized N-local identification. At T=0, both a_0 and x already vanish. At T=N one has U=0; (1) remains a priced rational compression, but its support is not certified disjoint from N. If U has a coordinate block, its existing zero block is available without this compression. No marking claim for a nonunit-support map is inferred in that branch.

For a fixed old state rho, with deterministic compiler choices, the labelled outcome (rho,q,R) has probability mu(rho)/r4(T). This is a pointwise transition, not a new uniform joint-shell law.

## 2. The sign-choice density guard

An alternative REAL eight-coordinate Householder map takes v to either target t_+=(0,q) or t_-=(0,-q). Its nonzero denominator can be taken as d_+=|v-t_+|^2 or d_-=|v-t_-|^2, and

    d_++d_-=4T.

When gcd(T,N)=1, a zero distance is immediate; otherwise testing both gcds either finds a proper factor or an N-unit denominator. This gives another priced pointwise transport, but it need not preserve quaternionic action. It is not used for the module computation below.

Choosing a sign according to these gcd tests need not preserve the uniform physical law of q. If the rule keeps q when its denominator is a unit and otherwise replaces it by -q, retain the original draw q_0 as a label. Keep proper-factor exits as separate outcomes. Each original draw still has probability 1/r4(T); a physical q has multiplicity k_rho(q) in {0,1,2} and probability k_rho(q)/r4(T), before any conditioning on successful compression. Testing only one sign per fresh draw terminates by compression or a proper factor with probability at least one half, by pairing antipodes. Conditioning only on compression outputs has its own rho-dependent normalizer. Neither convention justifies silently asserting a uniform physical q. The quaternion compiler in Section1 has the specified output q and avoids this sign folding.

## 3. The actual zero-axis lattice

Take the concrete primitive case a_0=1, so T=1+|x|^2. In the original O_L^2 the exact right-quaternion orthogonal module is

    {z:<v,z>=0}=w O_L,       w=(-conjugate(x),1),
    |w|^2=T.                                             (2)

Indeed z_1+conjugate(x)z_2=0 uniquely determines z_1 from the arbitrary integral z_2. Since R is right-linear and Rv=(0,q), write Rw=(q',0). Then |q'|^2=T and the ACTUAL transported lattice Lambda=R O_L^2 satisfies

    Lambda intersect (H times{0})=(q' O_L) times{0}.     (3)

The quaternion q' can be rational. Its coordinate lattice has real covolume T^2 and Gram matrix T I_4 in the displayed z coordinates. In particular every nonzero vector on this actual zero axis has squared norm at least T. The ambient coordinate axis O_L times{0} is a different lattice unless T=1. The rational matrix R and common-sublattice Smith data are computable in polynomial bit work; that does not turn (3) into a unit completion block.

Appending the unchanged U coordinates, an actual quaternion line orthogonal to (0,U,q), supported in the first zero axis and the U block, has the form

    F=(q' z,c,0),       z in O_L, c integral,
    <c,U>=0,           |F|^2=T|z|^2+|c|^2.              (4)

Thus at proposed height h' the correct short-frame fiber has equation

    <c,U>=0,       |c|^2+T|z|^2=h'.                    (5)

If h'<T, necessarily z=0. The supposedly free block then contributes nothing; the remaining task is a shell in the actual kernel of U without a four-free-unit summand. Replacing T|z|^2 by |z|^2 would discard the transported lattice. A dyadic height and preservation of the N-local marking do not authorize that replacement. Primitivity or saturation of a resulting frame also needs its actual lattice computation, not just its displayed norm.

## 4. An actual scaled-four-square terminal

There is a conditional source when the numerical coefficient is charged. Let F(v) be a written integer-valued concave quadratic in s variables, with positive-definite negative quadratic part. For supplied binary T>=1, emptiness and exact uniform sampling on

    {(v,z): T|z|^2=F(v), v in Z^s, z in Z^4}            (6)

cost

    (T(s+1))^(O(s+1)) poly(written bit height)           (7)

in expectation. No assertion that F/T is integer-valued on all prefixes is used.

Acquire one integer quaternion q_0 of norm T from the full source and write t=q_0 z. Then (6) is bijective with

    |t|^2=F(v),       conjugate(q_0)t=0 modulo T.       (8)

This is an ACTUAL derived coordinate congruence. The lattice q_0 O_L contains T O_L and has index T^2 in O_L, since left multiplication scales real four-volume by T^2. Its allowed residues modulo T are therefore exactly T^2 classes. Smith form or numerical residue enumeration lists them within polynomial(T) work. The inverse z=conjugate(q_0)t/T is integral precisely on these classes.

Apply the whole constrained-four-square source to this disjoint list of residue classes, with modulus T. Choose one common Jacobi bit-length bound L across all components. To preserve the whole joint law, collect all of their flatness-tree components into ONE mixture with the dependency's actual component weights and one raw Jacobi ticket followed by one full-shell draw/residue test. Every full (v,t) point belongs to one class and has the same one-attempt probability 1/(24 L Z), with Z the sum over all components. Do not choose a residue uniformly and invoke its internally normalized sampler. The same local feasibility, small-core enumeration, and thick-leaf lower bounds apply to every retained component. Adding T^2 class inventories leaves invoice (7). Exact inverse transformation gives uniform (v,z), including emptiness detection.

For (5), acquire an integer basis K of the kernel <c,U>=0 by Smith form and substitute c=Kv. Then F(v)=h'-|Kv|^2 satisfies the hypotheses. A supplied affine equation can similarly be solved first or declared empty. Invoice (7), not merely poly(log T), is the resulting actual next-core conditional. In a growing rank s, even a nominally subexponential numerical T must retain the exponent s in this charge. For example T=poly(log N) is compatible with the usual quarter-size rank; no such bound on T follows from the compression.

The earlier [scaled-summand affine-chart source](semiprime-recovery-2026-12-01/scaled-four-square-summands-on-affine-congruence-charts.md), 11185 bytes, SHA256 `b70bea251be5cfa06c8b6720de2935409bee01ab88707393415b07000913ba2f`, has a stronger special invoice for dyadic T when a compact complete affine chart cover certifies divisibility. Its chart acquisition and fixed-divisor transfer remain unchanged. The present construction instead acquires a full residue inventory for arbitrary T and retains its numerical cost.

## 5. Conditional normalization versus a next joint instance

In the primitive case(2), write C_h(U,T) for the cardinality of (5). It may vanish, and (7) decides this with its stated numerical cost. When it is positive, sampling q as in Section1 and then a uniform point of (5) gives labelled mass

    mu(rho)/[r4(T) C_h(U,T)]                            (9)

for each compatible labelled outcome. The new physical lattice in(3) still depends on the retained old state and the chosen transport. After forgetting labels, one must sum these actual preimage weights. Equation(9) is not the uniform next direct-family joint law; that would require the appropriate physical marginal proportional to its new fiber count, or a separately priced correction. The same issue is detailed in [Reconditioning after a dyadic four-frame deletion](reconditioning-after-a-dyadic-four-frame-deletion.md).

The operation in Section4 is a real normalized conditional with an explicit coefficient cost. What is not supplied here is an all-input small coefficient, a nonempty suitable dyadic-height fiber, a lattice-preserving replacement of(3) by a unit block, or the required next-joint Radon--Nikodym correction. This statement concerns the displayed reset and its exact fibers, not every possible coupling or transport.

Review receipt: ROOT identified the need to retain the common-sublattice glue; the author derived the exact zero-axis module and scaled congruence. Author, ROOT and structured independently whole-read the 9913-byte draft, SHA2565cf50766e97b9f156ab70fe3cb23917746770bf1a4ba682fc3761d68d977b436. Structured also whole-read the constrained-shell dependency. Author and structured read the complete common-L/older-source-credit diff to the 10502-byte draft, SHA2566a33208bfb7d4681b12a13da142678fc2e3c959995bfa4495c1492bbfd1986ed. All checks passed. Publication changes only the opening status and this receipt. The published bytes were read back and all workspace links were checked.
