# Independent non-specialist reader review

Date: 6 December 2026.

**Verdict: no substantive revision is needed.** The manuscript is self-contained at the appropriate level for a mathematically mature reader who knows basic algebra, linear algebra, and congruences but has not studied this point-listing method. Its detailed explanations support the proof rather than replace mathematical reasoning with introductory exposition. I recommend no rewrite. The one optional definition paragraph identified below has since been added by the parent agent; I separately reviewed that complete literal delta and approve it.

## Scope and independence

I independently read every line of all nine current top-level TeX files in `/Users/sasha/rumor/plane-curve-listing-manuscript-2026-12-05`, totaling 1,699 lines. I checked that the eight `\input` directives in `manuscript.tex` account for every other top-level TeX file. This was a whole-source reader audit, including the abstract, both theorem statements, proofs, application, scope section, and bibliography. Historical versions were not substituted for the current sources.

Only after completing that independent pass did I read the two earlier reports:

- `plane-curve-mathematician-reader-final-2026-12-05.md`, SHA-256 `cf6d65675aadf2908f1438af99f8b3ab38b7cc72ae687178300120053310e807`;
- `plane-curve-mathematician-reader-confirmation-2026-12-06.md`, SHA-256 `1e5609a20ee9bdd428e16c906a6aa77de665993016edb96d7010215e67c554d8`.

Their no-substantive-revision conclusions agree with this independent reading. No applicable `AGENTS.md` was present in the manuscript directory or its ancestors.

I recorded the PDF hash and confirmed that it has 23 pages. I did not inspect every rendered page, extract the whole PDF text, compile the manuscript, or claim a new source-to-render certification. Nor is this report a new full audit of every cited primary proof or of the historical comparisons in the introduction.

## Reasons for the verdict

The definitions and conventions needed to understand the result are in place. The introduction distinguishes an affine integer box from a box on primitive projective representatives and uses the parabola example to show why this affects the actual list. `manuscript.tex:42–51` separates numerical degree, coefficient encoding, binary bounds, and the output cost. The rational rather than geometric irreducibility hypothesis is explicit, as is the need to use individual factor degrees for reducible inputs. These are meaningful qualifications, not buried conventions.

The algorithmic overview supplies the argument's structure before the calculations: cover smooth points with small primes, lift smooth classes, build an auxiliary equation from coefficient congruences, and recover a finite intersection. Each of these steps is then justified. In particular, `prime-bank.tex:10–72` explains why a single prime bank covers all bounded smooth points without knowing them; `prime-bank.tex:105–161` handles chart selection, Euler's identity without division by the degree, every possible next digit, and the complete cost of the lifting tree. Neither good reduction of the whole curve nor a point oracle is being assumed.

The local construction is sufficiently explicit for a reader new to the method. `local-coefficient-lattice.tex:19–97` gives the coefficient recursion and proves that every actual point follows the resulting truncated graph. The divided-difference argument is especially useful: it supplies uniqueness over the finite ring rather than leaving an implicit appeal to a formal implicit-function theorem. The subsequent congruences explain exactly which powers of the modulus are required. The lattice index, its basis construction, and intermediate bit lengths are proved before LLL is applied. The choice `t=r-1`, the weighted norm, the strict cutoff, and the passage from divisibility to integer vanishing are all accounted for. The small parabola example clarifies the congruences without pretending to establish the general theorem.

The two counting arguments explain their choices as well as their estimates. In `projective.tex:43–110`, the exponent sums are computed explicitly, the finite-degree error is bounded, and the auxiliary degree grows only with written parameters. In `affine.tex:26–202`, the weighted triangle, its disjoint boundary strips, upward rounding, and exact cutoff computation are connected step by step. This makes the unequal-box exponents understandable without requiring prior familiarity with the determinant method. The complexity conclusions include monomial enumeration, lattice dimension, modulus lengths, per-class elimination, sorting, and writing the output.

The point recovery is not hidden behind an elimination oracle. `readout-and-scope.tex:11–160` explains the choice of an elimination direction, why the resultant is nonzero, why specialization does not produce an identically zero vertical polynomial, and how rational roots are recovered. It includes points at infinity, the return to original coordinates, singular points, normalization, and duplicate removal. The needed part of Gauss's lemma is supplied. This is enough to understand why the algorithm returns all and only the requested points, including when the input has several geometric components.

The optional bounded-search application also states its domain carefully. The vertex argument includes lower-dimensional bounded polytopes. The congruence-coset construction accounts for offsets and coefficient lengths. The projection theorem is applied only after a supplied bounded rational polytope and integer map have been constructed in fixed dimension. The final discussion explicitly distinguishes an algebraic weighted-generating-function identity from a proved algorithm for cancellation, and it retains the rules needed for forgotten coordinates and overlaps. Thus this section does not turn the listing theorem into an unproved general weighted-search algorithm.

The voice is natural mathematical prose. Motivations generally precede the technical choices; sentences explain why a hypothesis or inequality matters. The text avoids relying on phrases such as “clearly” to carry substantial inferences. Some elementary facts are explained, but they are precisely the facts that connect familiar algebra to the bit-complexity argument. The manuscript does not address the reader as a beginner. Replacing these passages with specialist shorthand would make the proof less accessible, while expanding them into textbook treatments of the imported algorithms would be unnecessary.

## Imported results and their use

The manuscript states the general algorithmic results at the strength actually used, then proves the listing-specific consequences. The following were also checked against bounded primary-source passages during this review:

- The [LLL paper](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf), Proposition 1.26 and Theorem 3.6: the supplied lattice basis is integral and full rank, its dimensions and entry lengths are bounded, and univariate rational factorization is used after clearing denominators and removing content. The manuscript derives its particular first-vector inequality rather than merely citing a short-vector oracle.
- [Kaltofen's paper](https://kaltofen.math.ncsu.edu/bibliography/85/Ka85_sicomp.pdf), abstract and introductory theorem: the deterministic guarantee is for a fixed number of variables, numerical degree, and coefficient size, with integer constant factorization excluded. The manuscript preserves all these distinctions and explains sparse-to-dense expansion in fixed dimension.
- The [Kannan–Bachem primary abstract](https://epubs.siam.org/doi/abs/10.1137/0208040): both intermediate bit lengths and multiplier matrices are covered. Here all HNF calls are to explicitly constructed nonsingular square integer bases. I did not obtain or reread the complete primary proof.
- [Barvinok–Woods, Theorem 1.7](https://www2.oberlin.edu/faculty/kwoods/research/gf-jams.pdf): the fixed-dimensional bounded rational polytope and integer linear image hypotheses match the constructed application. An affine offset is correctly handled by a monomial shift.

For Rosser–Schoenfeld, I checked the manuscript's stated range and its arithmetic use: the chosen `M` is above the stated threshold, has polynomial numerical size, and gives more than the required `K` primes. The linked primary endpoint and a scanned-copy endpoint were inaccessible through the browsing tool in this review. Accordingly, I do not claim a fresh primary verification of equation (3.8). This access limitation does not reveal an expository gap: the exact estimate, its range, the logarithm convention, and its application are all present in the manuscript.

These are statement-and-application checks, not whole-paper audits. The general proofs of HNF, LLL, and rational factorization need not be reproduced to make this manuscript self-contained for its intended reader.

## One optional local clarification

At `local-coefficient-lattice.tex:101–108`, the paragraph begins “Choose a monomial order on the original polynomial ring” and uses the ideal generated by a leading monomial. The concrete orders are defined later in `projective.tex:9–29` and `affine.tex:26–66`, and the required multiplicativity argument is proved in the local lemma. There is therefore no missing mathematical inference. Still, a reader unfamiliar with computational algebra may briefly pause at this first occurrence.

If a small edit is desired, replace that opening paragraph by the following. This is optional terminology clarification, not a prerequisite for the verdict:

> A monomial order is a total well-order on the monomials that is compatible with multiplication. The leading monomial of a nonzero polynomial is its largest monomial in this order. The ideal generated by a monomial consists of the polynomials all of whose monomials are divisible by it. Choose such an order on the original polynomial ring, and choose distinct monomials \(m_1,\ldots,m_r\) none of which is divisible by the leading monomial of the curve equation. In the projective case they all have the same degree \(D\); in the affine case their degrees may differ. The two applications below specify the orders and the lists.

No other replacement passage is warranted by this reading. In particular, the proof should not be enlarged merely to repeat routine field arithmetic or the full classical algorithmic theorems.

## Mathematical scope

The established result is deterministic complete listing of bounded points on a supplied rationally irreducible plane curve, at the stated unequal-box bit costs. Its application starts with supplied carrier data and does not acquire that data for an unrelated problem. The current manuscript neither states nor implies that the still-open all-input `L_N[1/4]` factoring goal has been achieved. This reader audit supplies no new factoring theorem, algorithm, experiment, or claim.

I created and updated only this review file. I did not modify any manuscript, historical source, PDF, ZIP, manifest, or earlier report, or run a build, Git command, source instance, or mathematical experiment. The parent agent's subsequent source edit is explicitly separated below from my original whole-source pass.

## Original whole-read bindings

The paths below are relative to `/Users/sasha/rumor/plane-curve-listing-manuscript-2026-12-05`. Source hashes were recorded before the independent reading. At the final-delta check the eight unchanged sources still matched; the original local source was verified in the preserved snapshot identified below. The PDF row records the artifact present during the original source reading.

| File | Lines / pages | SHA-256 |
| --- | ---: | --- |
| `manuscript.tex` | 103 lines | `79da5b2eab1dcf141f7c3d4e22ec455ad5c3d1c4c11a5d7f5fa7c517c3f495b6` |
| `introduction.tex` | 136 lines | `52eb49173d8e5e34c5870d15bf1ffda0922ed62101bc39056cf9ced60b10c446` |
| `preliminaries.tex` | 230 lines | `7abb3389b76ccf0de2962fae350d12ebcccc9b95bde4d551cbbb2560059bb6c2` |
| `prime-bank.tex` | 161 lines | `27a8c441fa87ef532f08abf04a3b6bc81d7a401ff724919f8b602081a0023e2a` |
| `local-coefficient-lattice.tex` | 282 lines | `1f8abdb13407889d0d44bf13b0a762870b37b027dc0a35451f11dbe49da82a1d` |
| `projective.tex` | 187 lines | `7b1d176fbba5b5b9428e73b0403426cb1051f463601a07ea90fbe91b2d261671` |
| `affine.tex` | 271 lines | `703c63be60288bf3d9ec92b1e9dab1f46b1273f59ff5b701d7161301be50cb50` |
| `readout-and-scope.tex` | 293 lines | `be53a86fa7a5b7c22b8f31f13971453ad754e9686e1228557fc08d59e8cba7c5` |
| `references.tex` | 36 lines | `4e78c1d2e3e13bc5104b05bdb21f7a1f01a6a37f8840f76cde72b4260fb6478f` |
| `manuscript.pdf` | 23 pages | `5431fa8d4604db9c9b5817fc1828792eb013fee31ce160bec1c3ff0e44d03dfc` |

## Subsequent definition-only revision

After receiving the substantive findings, the parent agent preserved the prior package under `versions/before-monomial-definition-2026-12-06` and inserted this paragraph immediately before the first “Choose a monomial order” paragraph:

> A monomial order is a total well-order of the monomials, compatible with multiplication: if \(m<m'\), then \(mh<m'h\) for every monomial \(h\). The leading monomial of a nonzero polynomial is its largest monomial in this order. A monomial lies outside the ideal generated by another monomial precisely when it is not divisible by that monomial.

I read the complete literal diff and independently compared the preserved and current local source. The change is exactly those six added source lines, including the separating blank line. The original snapshot has SHA-256 `1f8abdb13407889d0d44bf13b0a762870b37b027dc0a35451f11dbe49da82a1d`, matching the file I read in full. The final `local-coefficient-lattice.tex` has 288 lines and SHA-256 `79e2143eef11892046bbbd8204f8a68a86afbc02759dbcf3c6278892a3aee80a`. The saved `monomial-definition-clarification-2026-12-06.diff` has SHA-256 `53b231eeeaa23ea9bdc4f52564764c29bd9d0b0b73b940eefd5fa5a25ca3176b`. All other eight current TeX hashes match the table above, giving 1,705 current source lines.

The inserted definitions are correct. They introduce exactly the terminology the paragraph needs, and the local dummy monomials \(m,m',h\) do not create a substantive collision with later modulus or coefficient notation. They neither alter a hypothesis nor add a mathematical claim to the proof. The final source is therefore covered by the original nine-file whole reading plus this complete, definition-only delta review. No new whole-PDF reading is asserted.
