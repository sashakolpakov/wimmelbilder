# Coupled-target comparison after flipping one carrier prime

LOCAL static continuation of the [full corrected glue](/tmp/full-native-glues-with-a-factored-discriminant-correction-discussion.md) and [correction half](/tmp/halving-the-known-support-correction-between-real-unimodular-eigenlattices-discussion.md). The result is an exact comparison for a shared target, not yet a theorem about independently chosen real standardizations.

Write a supplied split correction J=P J0, with known prime norm p coprime to 2n, and replace it by J'=bar(P) J0. Their norm h is unchanged and literally J'/J=(p)P^(-2). Both use the same Hermitian rational space, metric bar(x)y/h on the correction line, and theta-action. At native primes both ideals are O; choose generators congruent to one modulo theta and the SAME full discriminant plane. Their resulting real unimodular lattices L,L' agree there. In one held coordinate the full-glue determinant identity gives

    det_O L'/det_O L=J'/J.                           (1)

This applies when only one factor of a two-prime correction is flipped; no conjugation isometry of the whole line is asserted.

Standardize L ONCE and retain the same standard ambient lattice, hyperbolic reference and target eigenlattice for BOTH comparisons. This is allowed by the correction-half theorem: both old lattices are real unimodular and theta-stable and agree with the target at N. The additional discrepancy is at the named p. Thus the common-target operation has the existing written bit invoice.

In one eigen-K-volume set det E_target=F det E(L)=F' det E(L'). The integral eigenmodule map and (1) give

    F'/F=P/bar(P),       Norm(F')=Norm(F).            (2)

Hence the helper ideal R and positive rational square root r in the correction-half recipe are IDENTICAL. Put G=F/((r)R), G'=F'/((r)R), C=G intersect O and C'=G' intersect O. At P,bar(P), G has exponents e,-e, and G' has e+1,-e-1; all other valuations agree. Intersection with O takes positive parts. Consequently, literally,

    C'/C=P             if e>=0,
    C'/C=P/(p)         if e<=-1.                     (3)

The named ideal P suffices to check the case, or test the two identities directly by HNF. No new norm is factored. The target pure-spinor ideal Jspin is the SAME, so the corrected halves H=Jspin/C and H'=Jspin/C' satisfy

    H' P/H=O           if e>=0,
    H' P/H=(p)         if e<=-1.                     (4)

Thus the principalizer is explicitly 1 or p. This coupled comparison returns the known orientation correction and creates no additional two-torsion. The helper labels agree and cancel.

A repeated prime is allowed. If J=P squared, then J'=(p); obtaining its norm p squared in the prescribed progression already supplies the corresponding ordinary modular square root. No positive rate for that event is implied.

Changing the real target independently needs a separate orthogonal/Clifford comparison. Changing the native full plane needs its actual orientation and determinant records. Neither follows just from having two halves of the same class. The valuation identity was independently checked with the quadratic supplier. No experiments, executable mathematical tests, archive edits or Git operations were used.
