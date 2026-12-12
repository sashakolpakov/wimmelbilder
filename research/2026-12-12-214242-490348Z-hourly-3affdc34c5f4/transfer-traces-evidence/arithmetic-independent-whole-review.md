# Independent arithmetic review

Whole-read final `attainable-modes-of-abelian-twisted-path-tensors.md`, 10,881 bytes, SHA-256 `1dd4833774bc941d8c3ff1044709445eeeae6359b4f479e3250135009e3e9a38`.

Result: PASS, including the explicit native-prime guard added to (4). No remaining correction requested.

The two first-return words begin with distinct edges. Their opposite concatenations remain distinct after transport to the chosen base, and their labels agree because the group is abelian. Independent choices in lambda copies therefore give 2^lambda zero-label blocks of common length ell=lambda*s. The short closed-walk generators contain every closed-walk pair by the stated telescoping identity. Since the ambient group has exponent ell, every integer combination can be represented using coefficients from 0 through ell-1. The generator-count and short-representative bounds are valid even when the group is exponentially larger than its presentation. Appending blocks proves both exact eventual support and the stated multiplicity lower bound.

Affine packet membership is a subgroup-sum test. When nonempty, its intersection is a coset of L_v intersect (J times {0}), giving the exact distinct-label count. The Hermite/Smith normal-form operations and compressed word description charge bit lengths, not group enumeration. The source explicitly distinguishes distinct-label counts from path multiplicities.

The all-length test is correct: enumerate active edge supports, require strong connectivity on their active vertices and the specified start, and impose positive balanced integral flows with total k. These conditions are precisely those needed for a directed Euler tour. The congruence and equalities define an affine lattice in at most m count variables; normal forms avoid adding one integer-programming variable per group coordinate. Fixed-dimensional integer feasibility supplies the stated fixed-m polynomial cost and the quoted m^{O(m)} parameter bound. This is a theorem-level algorithm, not an implemented component of this suite. The linked integer-programming and Parikh-image references were checked.

Rotation acts on all rooted closed words, including their starting vertex, and the fixed words are exactly repeats. The inverse native multiplication in (2) needs p coprime to lambda. The stronger support comparison uses primes greater than 4D as well, ensuring that p and q are units modulo ell. Multiplication then preserves L_v and carries its time sections as claimed. The explicit unit condition now also accompanies (4).

That guard is substantive. Independently checking one vertex with loops labelled 0 and 1 in H=Z/3 and mark 1_{0} gives F(1)=1, F(3)=2, F(5)=11 and F(15)=10922. Without the guard, the two sides of (4) are respectively 3 and 13 modulo 15. This is a scope counterexample to the unguarded statement, not a counterexample to the final theorem.

The small-lift conclusion correctly requires nonnegative integer marks and the actual integer sum, rather than a canonical modular representative. A branching contribution admitted at a saturated prime length already exceeds the promised bound. The remaining nontrivial cycles cannot close at primes larger than their dimensions; singleton one-loop contributions are unchanged by unit powering. Signed cancellation is expressly excluded and the example (2-1)^k=1 demonstrates why.

The checker and protocol were read in full. A fresh global-Python replay reproduced `results.json` byte for byte: 470 bytes, SHA-256 `5f2940c09be09d89038354c851c0fc5cc66118f19d41dcf5105900b51bc395fc`. The output records 668 support bits, 230 multiplicity bounds, 170 full-fiber counts, 34 native congruences and four symmetric zero-label readouts. The 160-coordinate binary fixture returns 2^160 labels and 2^64 in the specified packet at threshold 1296. It uses only a normal-form computation; it does not enumerate that group or count all paths in the large packet. These match the final finite paragraph.

This receipt is public-clear for the authorized checkpoint. Reviewed by the arithmetic-support agent, 12 December 2026.
