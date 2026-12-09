# Fresh mathematician-reader review

Date: 5 December 2026.

**Finding: no further material changes are needed for the requested readership.**

I read every current TeX source in `/Users/sasha/rumor/plane-curve-listing-manuscript-2026-12-05`: nine files, comprising 1,699 source lines. Before the source pass, I read the previous detailed, fresh-reader, independent-exposition, and notation/vertex reviews, together with the current README and assessment; I also read the current workspace audit. No applicable `AGENTS.md` was present in the package or its ancestor directories. The nine source hashes below match the latest independent notation-and-vertex review.

The review addressed definitions, motivation, substantial proof transitions, theorem hypotheses, applications of imported results, input and complexity conventions, and mathematical voice. The intended reader is a mathematician familiar with basic algebra, linear algebra, and congruences but new to this point-listing method.

The current text explains the distinction between affine integer boxes and primitive projective representatives before using it. It develops the smooth-prime coverage, local graph and its uniqueness, coefficient-congruence lattice, index and basis-size estimates, weighted LLL vanishing, projective and affine monomial counts, and exact finite intersections. It accounts for singular points, special fibers, points at infinity, normalization, filters, duplicate removal, and writing the output. Numerical degree, written coefficient length, binary box bounds, and intermediate bit lengths are distinguished explicitly. The examples and transitions make the argument detailed and accessible without popularizing it or substituting specialist shorthand for reasoning.

The imported Hermite normal form, LLL, rational polynomial factorization, prime-count estimate, and optional Barvinok–Woods projection guarantee are stated at the level needed here. Their constructed inputs and required hypotheses are explained. The manuscript derives the particular short-vector inequality and proves its application; it does not need to reproduce the general proofs of the classical algorithms. The optional projection section correctly retains the separate obligations for weighted evaluation and overlaps between projected pieces.

An independent scoped reader, `/root/manuscript_mathematician_reader/citation_application_reader`, read the two current independent reviews and the complete current `preliminaries.tex`, `prime-bank.tex`, `local-coefficient-lattice.tex`, `readout-and-scope.tex`, and `references.tex`. That reader separately found no material omission in the imported statements or their applications. This was a scoped citation/application review, not a second whole-manuscript certification. Neither reader repeated the prior full primary-paper audits.

The strongest-result scope is preserved: deterministic complete listing of bounded points on a supplied rationally irreducible plane curve, with the stated unequal-box bit costs. This manuscript does not establish an all-input expected factoring algorithm at exponent one quarter.

No material edit is proposed. No package file or versioned historical file was changed, and no compilation, experiment, or rendered-PDF audit was performed in this review. The root agent separately reported verification of the current 24 manifest payloads, PDF hash, and exact ZIP contents; those preservation checks are not claimed as work of this reader. This report records the completed source review without reopening it.

## Reviewed source bindings

All paths in this table are relative to `/Users/sasha/rumor/plane-curve-listing-manuscript-2026-12-05`.

| Source | Lines | SHA-256 |
| --- | ---: | --- |
| `affine.tex` | 271 | `703c63be60288bf3d9ec92b1e9dab1f46b1273f59ff5b701d7161301be50cb50` |
| `introduction.tex` | 136 | `52eb49173d8e5e34c5870d15bf1ffda0922ed62101bc39056cf9ced60b10c446` |
| `local-coefficient-lattice.tex` | 282 | `1f8abdb13407889d0d44bf13b0a762870b37b027dc0a35451f11dbe49da82a1d` |
| `manuscript.tex` | 103 | `79da5b2eab1dcf141f7c3d4e22ec455ad5c3d1c4c11a5d7f5fa7c517c3f495b6` |
| `preliminaries.tex` | 230 | `7abb3389b76ccf0de2962fae350d12ebcccc9b95bde4d551cbbb2560059bb6c2` |
| `prime-bank.tex` | 161 | `27a8c441fa87ef532f08abf04a3b6bc81d7a401ff724919f8b602081a0023e2a` |
| `projective.tex` | 187 | `7b1d176fbba5b5b9428e73b0403426cb1051f463601a07ea90fbe91b2d261671` |
| `readout-and-scope.tex` | 293 | `be53a86fa7a5b7c22b8f31f13971453ad754e9686e1228557fc08d59e8cba7c5` |
| `references.tex` | 36 | `4e78c1d2e3e13bc5104b05bdb21f7a1f01a6a37f8840f76cde72b4260fb6478f` |
