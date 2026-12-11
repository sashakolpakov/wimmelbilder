# Class keys without a supplied unit frame: external-source audit and native limit

This local note records an actual deterministic operation, but not a new all-input factoring bound. For a written order, all reduced ideals in one ideal class can be traversed without a supplied unit system. The cost depends numerically on the order regulator. In the held native field, the written units already bound that regulator sufficiently, so this recovers the existing canonical-key and birthday contractor rather than improving their residual-image bound.

The prior local proof is [Canonical ideal class representatives from a written full-rank unit subgroup](/tmp/canonical-ideal-class-keys-from-bounded-units-discussion.md), 13430 bytes, SHA256 `00a6a5ecfc99545e59bdcfd1fa636bfe2c3a05a186eb1b0258eb015b2d0d6baa`. Its independent elementary enumeration and its birthday law remain the applicable native source. This note does not duplicate that theorem under a new name.

## Published algorithmic input

Let an order \(O\) in a degree-\(d\) number field be given by its multiplication table. Put \(\Delta=|\operatorname{disc}O|\), \(S=2+d+\log(2\Delta)+\log(2+\|\mathrm{MT}\|_\infty)\), and let \(R_O\) be its regulator, with the usual rank-zero convention. Thiel's thesis works with arbitrary orders and arbitrary signatures. The needed statements are Theorem 5.2.8 (initial reduction), Lemma 5.1.17 (at most \(6^dR_O\) reduced ideals per class), Lemma 5.3.24 (all neighbors of a minimum), Lemma 6.2.10 (neighbor reachability), and Corollary 5.1.12 (bounded exact ideal representations). Section 4.3 supplies exact archimedean comparisons, including ties. In particular the neighbor cost at the minimum 1 is
\[
             (d\log\Delta)^{O(d)}\operatorname{poly}
                      (\log(2+\|\mathrm{MT}\|_\infty)+\log\Delta).
\]
These are bounds on all reduced ideals, not only a chosen path of infrastructure points. [Christoph Thiel, *On the complexity of some problems in algorithmic algebraic number theory*, 1995, Chapters 4--6](https://doczz.net/doc/7628808/on-the-complexity-of-some-problems-in-algorithmic-algebraic).

## Exact finite traversal

Given an invertible fractional ideal \(I\), first compute a minimum \(\alpha\) and the reduced ideal \(C=I/\alpha\). Starting at \(C\), keep a queue of reduced ideals. At every queued ideal \(D\), enumerate all neighbors \(\nu\) of its minimum 1 and insert \(D/\nu\), unless its exact rational Hermite representation has already been seen. Process every newly inserted ideal once. Return the lexicographically least exact representation in the queue.

To prove completeness, any reduced ideal in the class of \(C\) has the form \(C/\mu\) for a minimum \(\mu\) of \(C\). Connect 1 to \(\mu\) by a sequence of neighboring minima \(\mu_j\). Multiplication by \(1/\mu_j\) sends the next edge to a neighbor of 1 in \(C/\mu_j\). Thus the queue reaches the requested ideal. Conversely every edge stays in the same ordinary ideal class and preserves reducedness. Deduplicating ideals, rather than minimum elements, removes the infinitely many possible unit translations. The queue therefore terminates with precisely the finite invariant set of reduced ideals in the class.

Use the least positive denominator relative to the fixed order basis, followed by the integer column HNF, as each exact representation. An ideal containing \(O\) has a unique such pair. The reduced-ideal bound gives polynomial bit size in the order data. Hence lexicographic minimization is exact and involves no logarithmic rounding or tie-breaking in an approximate real coordinate. Equal class keys are equivalent to ordinary ideal equivalence.

Writing \(A\) for the input ideal length, a valid work bound is
\[
 \mathcal C_O(A)=d^{O(d)}\operatorname{poly}(A+S)
                  +(1+R_O)S^{O(d)}.                 \tag{1}
\]
No value or upper bound for \(R_O\) is needed to execute the algorithm. It is an output-sensitive bound on a terminating exact computation. No factorization of \(\Delta\), conductor, or class number is used. The conductor affects the written order and its regulator, but there is no separate numerical conductor factor in (1). One can retain the initial scalar and the neighbor-edge scalars in a shared multiplication circuit. A matched pair of keys then gives a principalizer circuit of size within the same traversal bound; expanding it as one large algebraic integer is unnecessary.

If a full-rank subgroup \(E\subseteq O^\times\) is supplied, its regulator satisfies
\[
                   R_E=[O^\times:E\mu(O)]R_O,
                   \qquad R_O\le R_E.
\]
The index is in the free unit group; torsion is immaterial. Consequently the held native bound \(R_E\le\exp(O(d\log s_f))\), together with \(S=\operatorname{poly}(s_f)\), pays (1) at \(\exp(O(d\log s_f))\) cost. This is an alternative literature-backed implementation of the prior native key, and an extension to inputs where no frame is supplied but the actual regulator is small. It does not create a small regulator for a general field.

## Consequence already present in the native key source

For \(\phi=F(1-\iota)\), compute the key of each written image ideal by binary ideal arithmetic and field-bounded reductions. Fresh birthday blocks of Haar original classes produce a collision after \(O(1+\sqrt{R_F})\) samples in expectation, where \(R_F=|\operatorname{im}\phi|\). Conditional on all image labels, the two original classes in the first collision remain independent uniform elements of one fiber. Their ratio is therefore Haar in \(\ker\phi\). Fresh blocks supply independent such ratios. For each retained good-support anti-ideal, one valid option obtains its principalizer by the published [marked binary PIP contractor](/Users/sasha/rumor/binary-ideal-powers-and-absolute-unit-marks-at-one-prime.md). Ordinary key-scaling circuit leaves can have denominators that are nonunits modulo \(N\), so their individual denominators must not simply be inverted modulo \(N\). The signed factored anti-profiles, exact integer span, and marked principalizers feed the existing native receiver unchanged. A fixed capped bank is compared with Haar using joint total variation before selection. These assertions, including the square-root residual charge, were already proved in the linked canonical-key note.

There is also a direct option when the initial and neighbor-edge scalars have been retained as the multiplication circuit above. The published [cancellation-aware native mark theorem, Sections 1--5](/Users/sasha/rumor/cancellation-aware-native-marks-for-multiplicative-circuits.md) applies to its explicit dense leaves, inversions and binary powers. It either exposes a proper coefficient gcd or normalizes every contribution as a power of \(T=U-1\) times a local unit. The final correction of a good-support principal ideal is locally a unit at all input primes, so its total exponent is zero and the theorem evaluates its mark modulo the full \(N\). The extra work is polynomial in the retained circuit and leaf data, with no additional marked frame or marked-PIP call. This alternative does not alter the native \(\sqrt{R_F}\) image-collision charge.

## What remains unsupported

The native task still needs an input-only partial annihilator \(F\) whose written length and remaining image are affordable, or a joint operation bypassing that image inventory. Canonicalizing one written ideal class does not supply either. The regulator bounds the number of reduced representatives *within one class*; it does not bound the number of different image classes.

The unknown maximal order is a separate issue. The traversal needs a basis of the order whose class is being keyed. Running it in \(O\) does not produce a key for \(IO_K\): several distinct \(O\)-components may merge after extension. The original units would bound the regulator upstairs as well, but that does not supply the unknown lattice \(O_K\). Testing that named elements are integral certifies candidate enlargements; it does not enumerate all maximal-order minima. The current overorder source obtains verified relations under its rational-minimum or fixed-field-minimum success conditions, and its last squared anti-relation filter is an identity test under a stated conductor condition. It is not an unconditional maximal-order class-key constructor. The version read here is [Starting the native factor search in an overorder](/tmp/native-overorders-and-minima-for-hidden-principalizers-discussion.md), 21655 bytes, SHA256 `8342b2ba8cc75ef8413c10283565c890039ed6261ba724a35377d3502b576767`.

For the suggested analytic route, the native norm-only partial zeta functions obey \(\zeta(s,[I])=\zeta(s,[\iota I])\), and their residues are class-independent. On the anti-image this is the symmetry \(g\leftrightarrow-g\). That ambiguity alone is not fatal: a birthday operation could test both a ratio and a product. The missing operation is a finely acquired finite fingerprint, with proved separation beyond known symmetries and a cost uniform in the held field data. Ordinary coefficient enumeration has a numerical norm cutoff; the supplied unit frame does not remove that cutoff. Neither the literature checked here nor the written native supplier pays that operation.

Thus this audit confirms a frame-free exact key algorithm with invoice (1), validates the scope of the prior native key, and locates the unresolved operation. It proves no all-input classical \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) factorization algorithm. No arithmetic experiment or Git operation was used.
