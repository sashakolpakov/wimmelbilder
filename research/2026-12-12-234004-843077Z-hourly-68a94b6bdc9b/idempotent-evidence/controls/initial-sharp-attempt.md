# Numerical issue before the frozen sharp replay

The first sharp sweep attempted to update each unit-circle term by multiplying its previous rectangular complex ball by a fixed root ball. At 192-bit precision, repeated rectangular enclosures accumulated wrapping error exponentially. A lower-bound assertion became undecidable when the computed total enclosed zero with radius about 8.29, rather than contradicting the asserted bound. The last displayed lower bound was approximately 0.4306708544.

The term update was replaced by a lookup of the precomputed root at the exact integer residue H*Q(u) modulo n. This computes the identical literal Dirichlet sum with no repeated unit-circle wrapping. No cohort, mathematical bound, assertion or precision was changed. The initial failed attempt did not complete a JSON result. The frozen sharp result and subsequent fresh replay use this corrected evaluation.
