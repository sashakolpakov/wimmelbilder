# Whole report and independent replay

I reviewed the complete 8023-byte report `recycling-split-primes-in-hensel-complement-anchors.md`, SHA-256 `5d2ad8b47b3908b4e35a1d2576f334547bab68f7dec14dd8c795f01e41c5840b`. I checked the protocol and hash bindings, the sign orientation in the fractional-ideal relation, the worked modulus-5 recycling example, all fixture summaries, and the row-span explanation.

I ran all 16 arms afresh in a separate directory. Every primary result was byte-identical to the supplied result. I then ran the independent PARI verifier and the retrospective rational-nullspace verifier against those fresh outputs. Both returned byte-identical verification files. The 65 forced reuses, 320 installed rows, 15234 ordinary and 8204 recycled collision pairs, all 16 saturated lattices, and zero extra pairs or gcd splits agree. The pilot evaluates the named 8 prior inputs and fixed search budget. Its comparison does not estimate a new-input success rate.

Whole-file and replay review passes. No correction requested.

Reviewer: connected-relations, 2026-12-12 UTC.
