# Mathematical reader report — 6 December 2026

**Conclusion: no necessary revision identified.** The current manuscript is a detailed, coherent account for a mathematician who does not already know the determinant method or its algorithmic implementation. I found no material hidden inference, missing hypothesis in an application of a stated algorithmic theorem, or unexplained change of complexity parameters. I recommend keeping the text as it stands. No replacement passages are proposed.

## Actual reading scope

I read every line of the current `manuscript.tex` and its eight included TeX files, including the bibliography: nine files, 1,705 lines and 84,776 bytes. I completed that reading before opening `manuscript-reader-recheck-2026-12-06.md`. The earlier report was a subsequent comparison, not a substitute for reading. Its SHA-256 is `e6b5553c1de55d02b1a2d84dd64928092be5174e4aa78325a93a1e68d2ba024a`.

No `AGENTS.md` was present at `/`, `/Users`, `/Users/sasha`, `/Users/sasha/rumor`, or the manuscript directory. All included files are directly in that directory. The source hashes were recorded before reading and rechecked afterwards; all nine matched. I did not read historical versions, inspect the rendered PDF, rebuild, run mathematical experiments, or use Git. This report is the only file I wrote.

## Substantive assessment

The distinction between affine integer bounds and primitive projective height is established before either theorem, with an example that illustrates the different output scales (`introduction.tex`, lines 3–40). The statements specify numerical degree, coefficient representation, binary side bounds and output normalization. They explicitly distinguish rational from absolute irreducibility.

The prime-bank argument explains why one finite list covers every bounded smooth point without knowing the points (`prime-bank.tex`, lines 20–72). It bounds an evaluated nonzero derivative and compares that integer with the product of the selected primes. The prime-counting estimate is stated with its threshold, and its application prices a search over a numerically small interval. The chart argument at lines 107–121 explains why the required dependent coordinate exists even when the prime divides the degree. The lifting argument proves both uniqueness of its next digit and the total class count.

The local construction is sufficiently self-contained for this audience (`local-coefficient-lattice.tex`, lines 19–204). It constructs the truncated graph by division by a proved unit and shows that the graph describes every actual point in the class, including projective chart coordinates with denominators prime to the chosen prime. The varying congruence precisions are explained by powers already supplied by the local parameter, with a useful worked example. The finite target group bounds the lattice index; the successive-congruence construction and Hermite normalization control intermediate lengths.

The vanishing lemma derives the precise LLL determinant estimate used, explains the precision choice, and turns the strict inequality into an integer test (lines 224–278). The leading-monomial argument at lines 280–287 excludes the input curve as a component. The method does not assume a shortest-vector algorithm, unknown rational points, or a parametrization.

Both monomial calculations supply the quantitative steps behind the claimed scales. The projective proof gives a finite error estimate and degree choice (`projective.tex`, lines 32–110), rather than substituting a limiting count for an algorithm. The affine proof calculates the disjoint strips, endpoints, ratio estimate, integer slope rounding and cutoff (`affine.tex`, lines 28–202). I checked the displayed transitions in both calculations. The assembly then prices the number of classes and the work at each class, includes singular points and duplicate removal, and handles narrow affine boxes. The output examples explain why writing a complete list can require the stated height powers.

The elimination argument answers the important finiteness questions explicitly (`readout-and-scope.tex`, lines 13–160). The selected direction makes both leading coefficients nonzero constants. The text proves the needed passage from polynomial coprimality to coprimality over the rational-function field, constructs a nonzero resultant, explains the finite specialized fibres, handles infinity, and bounds rational-root lengths. Rational irreducibility, including possible geometric reducibility, therefore does not conceal an unstated geometric-intersection assumption.

## Imported results and the final application

It is appropriate to cite the general polynomial running-time proofs of Hermite normal form, LLL and rational polynomial factorization. The manuscript states the guarantees needed and establishes the inputs to each application. Integer-basis hypotheses, fixed variable count, numerical degree, coefficient lengths and scalar content are explicit (`preliminaries.tex`, lines 95–230). Reproducing those algorithms' general proofs would not close an actual explanatory gap here.

The final application states the hypotheses of the Barvinok–Woods projection result and explains how its input is obtained (`readout-and-scope.tex`, lines 182–266). It covers bounded lower-dimensional polytopes, emptiness, congruence cosets and affine translations. The differentiation identity is explicitly separated from a complexity claim about weighted evaluation; forgotten-coordinate weights and overlapping projected pieces are correctly identified as further issues. I found no unpriced extension presented as a proved algorithm.

This pass checks the stated versions of the external results and the logical fit of their applications. I did not freshly reread the primary papers or revalidate the historical literature survey. The earlier report records its own primary-source checks; those are not relabelled as work performed in this reading.

## Audience and voice

The prose motivates constructions before calculating with them. Definitions of monomial order, lattice determinant and index, and the reduction conditions precede their substantial use. It assumes mathematical maturity while supplying the specialized facts needed for the proof. There is no need to turn the paper into a beginner's tutorial or add repeated elementary explanations.

I found no research-status, audit-receipt or conversational language intruding into the mathematical account. Discussion of written inputs and numerical bounds serves the bit-complexity statements. No extra pseudocode or stylistic rewrite is needed for completeness. The subsequent comparison with the earlier reader report produced no disagreement requiring a change.

This conclusion concerns deterministic listing of bounded points on supplied plane curves. It is not a formal verification, an exhaustive novelty assessment, or a claim of an `L[1/4]` factoring algorithm.

## Source identity

Paths are relative to `/Users/sasha/rumor/plane-curve-listing-manuscript-2026-12-05`.

| File | SHA-256 |
| --- | --- |
| `manuscript.tex` | `79da5b2eab1dcf141f7c3d4e22ec455ad5c3d1c4c11a5d7f5fa7c517c3f495b6` |
| `introduction.tex` | `52eb49173d8e5e34c5870d15bf1ffda0922ed62101bc39056cf9ced60b10c446` |
| `preliminaries.tex` | `7abb3389b76ccf0de2962fae350d12ebcccc9b95bde4d551cbbb2560059bb6c2` |
| `prime-bank.tex` | `27a8c441fa87ef532f08abf04a3b6bc81d7a401ff724919f8b602081a0023e2a` |
| `local-coefficient-lattice.tex` | `79e2143eef11892046bbbd8204f8a68a86afbc02759dbcf3c6278892a3aee80a` |
| `projective.tex` | `7b1d176fbba5b5b9428e73b0403426cb1051f463601a07ea90fbe91b2d261671` |
| `affine.tex` | `703c63be60288bf3d9ec92b1e9dab1f46b1273f59ff5b701d7161301be50cb50` |
| `readout-and-scope.tex` | `be53a86fa7a5b7c22b8f31f13971453ad754e9686e1228557fc08d59e8cba7c5` |
| `references.tex` | `4e78c1d2e3e13bc5104b05bdb21f7a1f01a6a37f8840f76cde72b4260fb6478f` |
