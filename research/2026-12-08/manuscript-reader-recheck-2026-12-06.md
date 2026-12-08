# Fresh manuscript reader audit — 6 December 2026

**Conclusion:** No required mathematical or expository revision was identified. The manuscript meets the requested standard of a detailed, substantially self-contained account for a mathematician unfamiliar with this method. It explains the reasons for its constructions and the hypotheses of its imported algorithms, rather than relying on unexplained invocations. No optional revision is requested.

## Actual reading scope

I freshly read every line of `manuscript.tex` and all eight included `.tex` files, including the bibliography, in `/Users/sasha/rumor/plane-curve-listing-manuscript-2026-12-05`. I read the current README only after completing the nine-source reading. Earlier review receipts and historical versions were not used as substitutes for reading. No applicable `AGENTS.md` was found at the directory's ancestors or within the manuscript directory.

The following SHA-256 hashes were checked at the beginning and again after the reading; all nine were unchanged.

| File | SHA-256 |
| --- | --- |
| manuscript.tex | `79da5b2eab1dcf141f7c3d4e22ec455ad5c3d1c4c11a5d7f5fa7c517c3f495b6` |
| introduction.tex | `52eb49173d8e5e34c5870d15bf1ffda0922ed62101bc39056cf9ced60b10c446` |
| preliminaries.tex | `7abb3389b76ccf0de2962fae350d12ebcccc9b95bde4d551cbbb2560059bb6c2` |
| prime-bank.tex | `27a8c441fa87ef532f08abf04a3b6bc81d7a401ff724919f8b602081a0023e2a` |
| local-coefficient-lattice.tex | `79e2143eef11892046bbbd8204f8a68a86afbc02759dbcf3c6278892a3aee80a` |
| projective.tex | `7b1d176fbba5b5b9428e73b0403426cb1051f463601a07ea90fbe91b2d261671` |
| affine.tex | `703c63be60288bf3d9ec92b1e9dab1f46b1273f59ff5b701d7161301be50cb50` |
| readout-and-scope.tex | `be53a86fa7a5b7c22b8f31f13971453ad754e9686e1228557fc08d59e8cba7c5` |
| references.tex | `4e78c1d2e3e13bc5104b05bdb21f7a1f01a6a37f8840f76cde72b4260fb6478f` |

## Concrete assessment

- **Definitions and motivation.** `introduction.tex:3–40` distinguishes the two notions of bounded point and supplies a useful parabola example. `manuscript.tex:42–94` states normalization, input representation, numerical-degree dependence, and the distinction between rational and geometric irreducibility. Lattices, index, Gram–Schmidt data, and monomial orders are defined before the proofs use them (`preliminaries.tex:95–182`; `local-coefficient-lattice.tex:101–111`).
- **Prime coverage and termination.** `prime-bank.tex:20–72` gives an explicit derivative bound, explains why its prime divisors cannot exhaust the bank, and prices the prime search. Lines 107–150 explain chart selection without dividing by the degree, the unique dependent Hensel digit, coverage of every lift, and the geometric-series count. The final prime-power overshoot is bounded explicitly at lines 152–158.
- **The main construction.** `local-coefficient-lattice.tex:47–97` constructs and verifies the finite local graph, including rational chart denominators. Lines 119–204 give the coefficient congruences, their lattice index, an explicit successive-congruence basis algorithm, and intermediate bit-length bounds. The worked example at lines 140–154 explains why different coefficients need different precisions. Lines 224–288 derive the LLL constant, explain the optimal integer precision choice, make the strict vanishing test exact, and exclude a curve component.
- **Quantitative height scales.** `projective.tex:32–110` derives the retained monomial count, the weight sum, the error at most `36/D`, and the finite degree that absorbs it. `affine.tex:28–202` gives computable integer slopes, disjoint boundary strips, their exact endpoint counts, the ratio estimate, and both rounding losses. I checked the displayed transitions; no missing limiting argument or real-number oracle is being assumed.
- **Complete algorithm and bit cost.** `projective.tex:112–163` and `affine.tex:204–261` assemble finite procedures, price each leaf, filter outputs, recover singular points, handle narrow affine boxes, and remove duplicates. The input/output and termination requirements are satisfied in prose; a separate pseudocode listing is not necessary for completeness.
- **Exact elimination.** `readout-and-scope.tex:13–116` supplies the direction search, unimodular coordinate change, the necessary Gauss-lemma argument, a nonzero resultant, finite specialized fibres, and the chart at infinity. It also controls coefficient and rational-root lengths. Thus finite intersection and completeness are proved, not inferred merely from a factorization citation.
- **Applications and scope.** `readout-and-scope.tex:162–282` explains its supplied polyhedral inputs, lower-dimensional and empty cases, affine-congruence substitution, and the hypotheses of the projection theorem. It distinguishes the algebraic weighted-sum identity from a priced algorithm for cancellation, forgotten-coordinate weights, and overlapping pieces. The output-size examples in `projective.tex:165–187` and `affine.tex:263–271` explain the height exponents.
- **Mathematical voice.** The prose is connected, explanatory, and appropriate for a non-specialist mathematician. It answers the consequential “why” questions without chatty status language or unexplained proof shortcuts. The existing detail should be retained; increasing the length is not needed.

## Imported results and limits of this review

The classical algorithms remain explicit external dependencies. Their general running-time proofs need not be reproduced in this manuscript. I checked the following primary statements against their uses:

- [Kannan–Bachem, publisher abstract](https://epubs.siam.org/doi/10.1137/0208040): polynomial bounds on operations and intermediate bit lengths, including transformation matrices. This supports the version stated at `preliminaries.tex:112–134`; I did not reread its complete proof.
- [LLL, Proposition 1.26 and Theorem 3.6](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf): the integral-basis reduction cost and rational polynomial factorization. The manuscript independently derives the short-vector estimate it uses.
- [Kaltofen, abstract and introduction](https://kaltofen.math.ncsu.edu/bibliography/85/Ka85_sicomp.pdf): deterministic factorization for a fixed number of variables, with numerical-degree and coefficient-length complexity, without requiring prime factorization of the scalar content.
- [Rosser–Schoenfeld, Corollary 3, equation (3.8), p. 69](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf): the exact prime-interval estimate and threshold used in `prime-bank.tex:54–72`.
- [Barvinok–Woods, Theorem 1.7](https://www2.oberlin.edu/faculty/kwoods/research/gf-jams.pdf): a bounded rational polytope in fixed dimension and an integral linear projection. The manuscript's application establishes these conditions and treats an affine translation separately.

For the historical discussion I additionally checked [Elkies, Theorem 3](https://arxiv.org/pdf/math/0005139) and [Binyamini–Cluckers–Kato, Theorem 1 and Corollary 12](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/plms.70016). This was not an exhaustive novelty review or a fresh validation of every historical citation.

This is a source-level mathematical and reader audit, not a formal proof or a new rendered-PDF inspection. I made no manuscript edits, ran no build or mathematical experiment, and used no Git commands. The audit concerns deterministic plane-curve listing only. It makes no `L[1/4]` integer-factorization claim; that separate goal remains open.
