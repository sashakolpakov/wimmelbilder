# Independent mathematician-reader confirmation

Date: 6 December 2026.

**Finding: the current manuscript is sufficiently self-contained, detailed, and naturally written for a mathematically mature reader who is new to this method. No substantive revision is needed.**

I first read the earlier whole-reader receipt, `plane-curve-mathematician-reader-final-2026-12-05.md` (SHA-256 `cf6d65675aadf2908f1438af99f8b3ab38b7cc72ae687178300120053310e807`), then independently read every line of all nine current TeX sources, in manuscript order: 1,699 lines in total. Every source hash matches that earlier receipt. No applicable `AGENTS.md` was present in the package or its ancestor directories.

The review covered definitions and motivation, proof transitions, hypotheses and uses of imported results, exceptional cases, bit costs, and mathematical prose. In particular:

- The opening distinguishes affine integer boxes from bounded primitive projective representatives and explains the effect on both the output and the work. The bit model separates numerical degree, coefficient length, and the binary lengths of the bounds.
- The prime-bank argument explains uniform coverage without knowing any target point. Smooth chart selection, Euler's identity without division by the degree, digit lifting, and the number and sizes of the visited classes are justified.
- The local proof constructs the truncated graph and proves its uniqueness at every actual target. It explains the coefficient congruences, their index bound, the successive lattice-basis updates and their bit lengths, weighted LLL reduction, the choice of precision, and strict integer vanishing. The worked example helps connect the congruences to the argument.
- The projective and affine sections motivate their monomial choices, derive their finite estimates, explain the rounding and auxiliary-degree choices, and account for the resulting modulus and per-class work. Their leading-monomial arguments explain why the auxiliary cannot contain the input curve.
- Exact elimination is developed rather than invoked as a point-listing oracle. The text explains the coordinate change, the relevant part of Gauss's lemma, nonvanishing of the resultant, specialization, rational-root recovery, infinity, singular points, normalization, filters, and duplicate removal. Output and intermediate coefficient lengths are included.
- The optional bounded-search application explains its polyhedral optimization and congruence-coset construction. It states the projection result it imports and explicitly separates that guarantee from the additional costs and conventions needed for weighted evaluation and overlaps.

I found no substantive application hidden behind an unexplained “known fact.” The general polynomial-time guarantees for Hermite normal form, LLL, and rational polynomial factorization are stated with the parameters used here and attributed to their sources. The manuscript then explains the constructed inputs and the consequences it needs. The small-prime estimate is stated with its range and its numerical application; the optional Barvinok–Woods statement includes the fixed-dimension and supplied-polytope hypotheses. Reproducing the general proofs of these classical theorems is not necessary for self-containment at this stated level. This review checks their exposition and application; it does not claim a new full audit of the cited primary papers or of every historical comparison in the introduction.

The prose supplies reasons for the choices before or alongside the calculations. It is detailed without assuming prior familiarity with this listing method or addressing the reader patronizingly. I found no genuine gap that warrants proposed replacement wording or a bulk rewrite.

The PDF is the current 23-page artifact. Its hash and all nine source bindings match `revision-verification.json`. I extracted text from all 23 pages, checked their sequence and endpoints, and found no unresolved question-mark references. A source-level check likewise found no undefined internal references or citation keys. These are content-binding and text checks, not a new visual inspection of rendered pages or a new compilation.

The mathematical scope remains deterministic complete listing on a supplied rationally irreducible plane curve with the stated box bounds and bit costs. This receipt makes no claim that an all-input expected factoring algorithm of exponent one quarter has been proved.

Only this confirmation file was written. No manuscript or historical file was changed, and no build, Git command, factoring experiment, or historical stopped task was run or reopened.

## Exact reviewed bindings

Paths below are relative to `/Users/sasha/rumor/plane-curve-listing-manuscript-2026-12-05`.

| File | Source lines | SHA-256 |
| --- | ---: | --- |
| `manuscript.tex` | 103 | `79da5b2eab1dcf141f7c3d4e22ec455ad5c3d1c4c11a5d7f5fa7c517c3f495b6` |
| `introduction.tex` | 136 | `52eb49173d8e5e34c5870d15bf1ffda0922ed62101bc39056cf9ced60b10c446` |
| `preliminaries.tex` | 230 | `7abb3389b76ccf0de2962fae350d12ebcccc9b95bde4d551cbbb2560059bb6c2` |
| `prime-bank.tex` | 161 | `27a8c441fa87ef532f08abf04a3b6bc81d7a401ff724919f8b602081a0023e2a` |
| `local-coefficient-lattice.tex` | 282 | `1f8abdb13407889d0d44bf13b0a762870b37b027dc0a35451f11dbe49da82a1d` |
| `projective.tex` | 187 | `7b1d176fbba5b5b9428e73b0403426cb1051f463601a07ea90fbe91b2d261671` |
| `affine.tex` | 271 | `703c63be60288bf3d9ec92b1e9dab1f46b1273f59ff5b701d7161301be50cb50` |
| `readout-and-scope.tex` | 293 | `be53a86fa7a5b7c22b8f31f13971453ad754e9686e1228557fc08d59e8cba7c5` |
| `references.tex` | 36 | `4e78c1d2e3e13bc5104b05bdb21f7a1f01a6a37f8840f76cde72b4260fb6478f` |
| `manuscript.pdf` | 23 pages | `5431fa8d4604db9c9b5817fc1828792eb013fee31ce160bec1c3ff0e44d03dfc` |
