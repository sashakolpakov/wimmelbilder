# Finding a grouped syndrome decomposition before exact search

This is a conditional receiver for the quarter-time arithmetic objective. It removes the need to supply a favorable decomposition of a particular written presentation. It does **not** prove that a favorable presentation of the divisor relation exists or can be acquired within the required budget.

## Written input and measured parameter

Partition the Boolean variables z into disjoint blocks B_1,...,B_m of size at most a. Each block has a written local predicate P_i on its own variables; its value on a supplied word is computable in polynomial written-input work. The remaining constraint is the explicitly written affine system H z=t over F_2. All original output bits used below are designated ports, or have a separately paid decoder.

An arbitrary written constant-arity Boolean constraint system has this form: give every local predicate private copies of its variables, put equalities between copies in H, and assign each pre-existing affine row to designated representatives. Add singleton blocks for variables occurring in no local predicate. Consistent copies give a unique lift of each original assignment. This transformation prices all copies and all equality rows; it does not assert that the resulting parameter is small.

For a set I of blocks write H_I for the columns belonging to their union and define

    f(I)=rank(H_I)+rank(H_complement(I))-rank(H).

Equivalently f(I)=dim(im H_I intersect im H_complement(I)). Let w_* be the minimum, over subcubic trees whose leaves are the m blocks, of the largest f-value of an edge cut. For m<=1 handle the input directly and set w_*=0. The right-hand side t and the values of the local predicates do not enter this particular parameter.

## Discovery has singly exponential cost

The function I -> rank(H_I) is submodular: the union of column sets respects unions and intersections because the blocks are disjoint. Consequently f is integer-valued, symmetric, submodular and zero at the empty set. Its value is obtained by Gaussian elimination. Also c=max_i f({i})<=a. For m>=2, every decomposition has width at least c, so a proposed cap k<c can be rejected immediately.

Use the general connectivity-function approximation theorem of Oum and Seymour in the explicit formulation of Theorem 5.3, Section 5 of [Korhonen and Oum, version 2](https://arxiv.org/html/2601.04756v2). Given a value oracle of cost gamma, it either certifies w_*>k or returns a decomposition of width at most 3k+c in 2^{O(k)} gamma m^{O(1)} time when c<=k. This uses only an approximation, whose constant factor is harmless here. The exact-width algorithm's additional 2^{O(k^2)} cost is not used. The original singleton-at-most-one formulation is in [Oum and Seymour](https://mathsci.kaist.ac.kr/~sangil/pdf/rwdfpt.pdf); the cited 2026 statement explicitly covers larger singleton values.

For a deterministic attempt bound, instantiate the theorem's abstract submodular minimization subroutine with an exact deterministic polynomial value-oracle algorithm, for example [Schrijver](https://ir.cwi.nl/pub/2108/2108D.pdf). All rank values here are integers of polynomial bit length. The faster stochastic minimization bound mentioned in the 2026 paper is unnecessary. This retains the stated singly exponential dependence and polynomial bit overhead.

Thus, with a computable cap k>=1, one can either certify w_*>k or construct an actual block tree with width at most 4k in 2^{O(k)} poly(written input) bit work. Every reported tree can additionally be checked by direct ranks on its cuts. Constant-arity nonlinear blocks remain intact: they are the ground elements, not individual ports of an ungrouped decomposition.

## Exact counting, feasibility and original-coordinate recovery

First test consistency of H z=t. Root the discovered tree on an edge. At a subtree I its potentially completable partial syndromes form the affine space

    D_I=im H_I intersect (t+im H_complement(I)).

For a consistent linear system this is nonempty and has dimension f(I). A particular point and a direction basis are found by linear algebra. It has at most 2^{4k} elements on the discovered tree. The root has the single syndrome t.

At a leaf i enumerate its at most 2^a local words. Keep only words satisfying P_i, and count them according to H_i z_i in D_i. At an internal node, for every pair of child syndromes add them and retain the sum only if it belongs to D_I. Multiply the two integer counts and add to the appropriate parent entry. Disjoint blocks make this precisely the number of satisfying assignments, without independence assumptions on the constrained distribution. Values outside D_I have no linear completion and cannot contribute to any solution. Counts have at most n+1 bits for n=number of ports. The full computation costs 2^{O(k+a)} poly(written input) bit operations.

A positive root count yields an actual satisfying word by backtracking through a positive product at each node and then through a retained leaf word. Soundness is checked against the original equations and the required output condition. Counts are original-assignment counts only under the stated unique-copy lift; more general encodings with variable multiplicities still support feasibility and a sound decoded witness if their exact extension property and decoder are supplied.

The same tree and the same H work after any sequence of pins to original coordinates. Restrict the local predicate at one designated copy of each pinned variable. Copy equalities propagate the restriction. This does not add rows to H or increase f. Hence original-bit prefix search and interval decomposition can reuse the discovered tree; the extra calls and their polynomial bit cost must be counted. Merely keeping unpriced, nonlinear output coordinates is not covered.

The companion finite result [deriving affine relations on a tree decomposition](external-read-snapshot-separator-affine-consequences-2026-12-07.md) also turns this block tree into bounded-degree consequences by introducing affine syndrome coordinates. Internal bags contain at most three syndrome blocks; leaves contain one local block and its syndrome. Bag size is at most a+3(4k). Its compact local derivation cost is singly exponential in k+a. Expanding all original-variable degree-d monomials still costs n^{O(d)}; this receiver uses the local tables instead.

## What random affine rows can and cannot change in this parameter

Keep the blocks, the local predicates and all ports fixed. If H' is obtained from H by appending r rows, ranks of every column restriction only increase and total rank increases by at most r. Therefore, for every cut,

    f_H'(I) >= f_H(I)-r.

Taking the maximum over a tree and then the minimum over trees gives w_*(H')>=w_*(H)-r. In fact |f_H'(I)-f_H(I)|<=r, since each restricted rank increment is at most the total rank increment. It follows that |w_*(H')-w_*(H)|<=r. Changing only t changes neither cut widths nor their optimum.

This is a statement about the fixed written presentation. Hash-dependent affine elimination, constant propagation that rewrites local predicates, inferred constraints, or a different circuit can change that presentation. No width lower bound for those transformed presentations follows from this inequality. Conversely, uniqueness of a surviving solution supplies no width bound for the unchanged H.

## A paid preprocessing step that can depend on the output value

The fixed-matrix warning does not prohibit a value-dependent rewrite. Enumerate the allowed local words T_i and their affine hulls A_i. Form the global affine relaxation U={z: H z=t and z_i in A_i for all i}. If U is empty, reject. Project U onto each block and delete words of T_i outside that projection; recompute their affine hulls and repeat. Empty local tables also certify rejection.

Every genuine solution survives, because it belongs to U at every pass. If a nonempty block table changes, its new hull is contained in a proper affine subspace of its old hull: its old hull cannot be contained in the projection when an old word was outside it. Thus the sum of the local hull dimensions strictly decreases. There are at most n changing passes, followed by a stability check. Explicit local enumeration and linear algebra give 2^{O(a)} poly(written input) bit work. At stability the local hull equals the projection of U, but this asserts completion in the affine relaxation, not completion satisfying all other nonlinear tables.

Write each final hull injectively as z_i=o_i+B_i y_i. The remaining linear constraint has block columns H_i B_i and right-hand side t-sum H_i o_i. Local allowable words and the original named ports have unique, paid descriptions in y_i. Counts and witnesses lift bijectively. As the hulls shrink, each column span H_i dir(A_i) shrinks. For any fixed block cut both side spans shrink, so their intersection dimension cannot increase. This gives a computable parameter of the actual output-dependent rewritten presentation. No global substitution that mixes different blocks is used for this monotonicity assertion. Prefix pins on original ports remain within the local table containing their affine readout.

There is also a bounded-degree account of this pass in the original port variables. For this statement use the written local equations or the local violation polynomial obtained from its truth table in 2^{O(a)} work. A removed word violates a block-local affine consequence of the current global affine relaxation. Derive that affine consequence by row operations on H and the current local hull equations, then multiply by the word's literals to derive its exclusion indicator at degree at most a. For an empty affine relaxation the final contradiction is an affine row-operation step after local hull equations have been derived; the full original-variable derivation uses degree at most max(a,1). Each valid local hull equation is a sum of already excluded word indicators. This is bag-supported inference, not an assertion that a global degree-a monomial array has small size. The companion separator note supplies the same local indicator reasoning.

For an AND table z=xy, the affine relation x+y=1 forces z=0 under this pass even when neither input is fixed; x+y=0 forces z=x. These identities have a literal arithmetic occurrence for odd multiplication: after the low bits c_0=q_0=1, the next output bit gives c_1+q_1=N_1 and the next carry is c_1 q_1. That carry is zero when N_1=1 and equals c_1 when N_1=0. This establishes a real output-dependent local rewrite, not a bound on all later columns or on the final width.

## Exact missing arithmetic hypothesis

Let Q_N=(log N)^{1/4}(log log N)^{3/4}. A sufficient arithmetic theorem would provide a public randomized constructor, on every sufficiently large applicable composite N, with a deterministic exp(O(Q_N)) attempt budget. It must output the above fully written port system, with written length exp(O(Q_N)), maximum local arity O(Q_N), a computable cap k_N=O(Q_N), and a paid polynomial-time output decoder. Every accepted word must decode to a genuine proper divisor of N. The optional preprocessing above can be included in the attempt budget, with w_* measured on its final presentation. The event

    the written system is nonempty AND w_*<=k_N

must have probability at least exp(-A Q_N) for a universal constant A. One may instead prove the event conditional on an independently priced isolation event, multiplying the two probabilities. Isolation is not necessary for the counting receiver itself.

Under these hypotheses, the discovery and dynamic program above cost exp(O(Q_N)) per attempt and return a verifiable factor on the stated event. Fresh attempts give expected exp(O(Q_N)) bit work. Polynomial preprocessing for primes and powers, verified recursive splitting, and a fixed finite exceptional range preserve that order when the constructor theorem is uniform over the recursive inputs. Failed constructors, failed width tests and empty systems are all charged.

No such arithmetic constructor/width theorem is proved here. In particular the available polynomial-size divider and multiplier encodings only establish a written input, not w_*=O(Q_N). The result narrows the outstanding theorem: small grouped syndrome width no longer needs to come with a separately supplied favorable tree.
