# Manuscript review for a non-specialist mathematician

6 December 2026. Reviewer: `/root/manuscript_mathematician_exposition`.

**Verdict: the current manuscript meets the requested standard. No substantive expository rewrite is needed.** It presents the actual listing argument in enough detail for a mathematically mature reader outside this particular subject to follow the constructions, the proofs of completeness, and the bit-cost estimates. Its prose explains the choices that drive the proof. It does not address the reader as a beginner, and it does not replace a missing argument with a citation or with “clearly.” I recommend retaining the current text.

“Self-contained” here has the usual mathematical meaning: the article proves its listing-specific arguments and explicitly states the classical computational results it imports. It does not reproduce the complete proofs of polynomial-time Hermite normal form, LLL, or rational polynomial factorization. It states exactly what those results supply, explains the relevant machinery, checks the conditions of their applications, and separately proves the quantitative consequences used in this article. This is an appropriate boundary for a non-specialist mathematician; repeating entire algorithmic textbooks would not improve this manuscript.

## What I actually read

I first read the prior whole-source report, `manuscript-non-specialist-readability-review-2026-12-06.md`, and the final acceptance/checksum record. I then read every line of all nine **current** top-level TeX files, including the abstract, both theorem statements, all proofs, the application, scope statement, and bibliography: 1,705 lines in total. The eight input directives in `manuscript.tex` account for all eight remaining files. This is a new whole-source editorial reading, but it is not blind to the earlier reviews; those were read first as instructed. I did not substitute a prior review's conclusion for reading the manuscript itself.

No `AGENTS.md` was present in the manuscript directory, its descendants, or the filesystem ancestors checked for this task. I did not inspect historical source versions as substitutes for the current text. I recorded the current PDF and ZIP hashes, but did not render or inspect their pages, rebuild them, or claim a new source-to-PDF certification. The previous acceptance record supplies that separate history.

## The questions the text answers

| Reader's likely question | Where the current text answers it | Assessment |
| --- | --- | --- |
| Which points are being listed, and what is bounded? | `introduction.tex:3`, `manuscript.tex:42` | Primitive projective representatives and literal affine integer boxes are distinguished, with a parabola example showing why they differ. Numerical degree, written coefficient length, binary box bounds, and the cost of writing the list are explicit. |
| Why should one fixed list of small primes cover points we have not found? | `prime-bank.tex:10` | The derivative-value bound and the product-of-primes contradiction are proved. Content removal prevents reduction to the zero polynomial. The prime supply and its numerical search cost are stated and checked. |
| Why does a smooth residue give all the needed lifts? | `prime-bank.tex:105`, `local-coefficient-lattice.tex:19` | The digit equation, the invertible derivative, and the count of all lifts are derived. Euler's identity is used without division by the degree, so primes dividing the degree are not quietly discarded. |
| Why can the same local graph describe every actual point in the class? | `local-coefficient-lattice.tex:19` | The coefficients are constructed recursively in the truncated ring. A divided-difference identity proves uniqueness for every actual point, including projective coordinates with denominators prime to the modulus. |
| Where does the lattice come from, and how is it actually computed? | `local-coefficient-lattice.tex:99` | Each coefficient congruence is motivated by the power of the free coordinate. The kernel, index bound, successive congruence updates, Hermite normalization, and intermediate bit lengths are all supplied. The new monomial-order definitions precede their first use. |
| Why does a short vector give a second equation rather than merely a small number? | `local-coefficient-lattice.tex:206` | The weighted determinant bound and LLL inequality are derived. The precision choice is optimized explicitly. The text then combines integer divisibility with a strict absolute-value bound and proves that the resulting polynomial is not a multiple of the curve equation. |
| Why are the height exponents exactly those in the statements? | `projective.tex:43`, `affine.tex:68` | The exponent sums and boundary-strip counts are explicit. Finite-degree errors, upward rounding, and exact integer computation of the cutoffs are accounted for. The affine and projective choices are motivated before the estimates. |
| How do we recover every point, including special fibers and points at infinity? | `readout-and-scope.tex:11`, `readout-and-scope.tex:38` | The elimination direction is found by a finite grid argument. The resultant is defined through a linear map and proved nonzero. Constant leading coefficients control specialization. Rational-root extraction, the chart at infinity, and polynomial written sizes are explained. |
| What about singular points, geometric components, or repeated outputs? | `readout-and-scope.tex:118` | A nonzero partial gives a finite singular candidate list; all partials and original bounds are tested. Rational irreducibility is kept distinct from geometric irreducibility. Normalization and duplicate removal are part of the algorithm and cost. |
| Does the bounded-search application assume an unspecified oracle? | `readout-and-scope.tex:162` | The input polytope, affine readings, and tests are supplied. The vertex argument covers lower-dimensional polytopes. Congruence-coset construction and projection are explained. The weighted generating-function identity is explicitly separated from a paid cancellation algorithm and from the treatment of forgotten coordinates or overlaps. |

The most effective passages explain why a technical choice is made before using it. Examples include increasing the auxiliary degree with the binary height to absorb an exponent error, choosing `t=r-1` after displaying the competing divisibility and determinant effects, and using constant leading coefficients to avoid exceptional zero fibers in elimination. These explanations give the reader a reason to remember the calculations rather than merely a sequence of equations to verify.

## Imported facts and their applications

The manuscript handles its external ingredients at the right level of detail.

- **Exact arithmetic and normal forms.** The text gives elementary length estimates, a concrete congruence-update construction, and the determinant/index interpretation. The imported Hermite theorem is expressly a polynomial-bit theorem with transformation matrices, not a claim about unconstrained row operations.
- **LLL.** The reduction conditions and polynomial-cost guarantee are stated. The manuscript explains the elementary basis operations and derives the particular first-vector bound it needs. It does not assume a shortest-vector oracle.
- **Polynomial factorization.** The fixed-variable and numerical-degree qualifications are explicit, as is the exclusion of integer prime factorization of a scalar. The rational-root theorem is used for output-length bounds, not as an instruction to enumerate divisors. The subsequent finite-intersection algorithm is proved rather than outsourced to an unspecified point-finding routine.
- **Prime supply.** The precise prime-interval estimate, its range, and its logarithm convention are displayed. The paper shows why its chosen interval is within that range and why exhaustive trial division there is polynomial in the written input.
- **Barvinok–Woods.** The supplied bounded polytope, fixed dimension, and supplied integer projection map are all stated. The preceding construction reaches exactly those hypotheses; the manuscript does not infer an arbitrary weighted-search algorithm from the theorem.

I evaluated these statements and applications as written. This review is **not** a new whole-primary-paper audit, and I did not browse the primary literature or reassess the historical novelty claims. The prior report records its separate bounded primary-source checks. An editorial verdict should not be presented as stronger literature verification than was performed.

## Voice, level, and proposed edits

The voice is ordinary mathematical prose: concrete, restrained, and explanatory. It treats familiar algebra and analysis as familiar while supplying the specialized computational connections needed for this proof. It contains no research-log hashes, agent-status language, or preservation machinery in the reader's mathematical argument. The examples illustrate a genuine distinction or an inequality; they do not replace the proof. The reader is not repeatedly told that an argument is easy or obvious.

I found no substantial unexplained transition that calls for a replacement paragraph. **Proposed replacements: none.** Rewriting a passage merely to create new editorial activity would risk making an already coherent proof less precise. The current definitions of monomial order, leading monomial, and monomial divisibility address the small terminology issue found in the earlier review.

The manuscript proves complete deterministic bounded point listing for a **supplied plane curve**. It does not claim to acquire a suitable factoring source or to prove the separate expected `L_N[1/4]` factoring goal. Its supplied-carrier qualifications must be retained. This review neither upgrades that scope nor supplies a new strongest-result or novelty assessment of the entire repository.

## Preservation and coverage inventory

Only this new review file was written. No manuscript source, PDF, ZIP, checksum list, historical review, or prior acceptance record was modified. No build, Git command, mathematical instance, solver, or numerical experiment was run. A mistakenly broad initial `AGENTS.md` filename search was stopped; the actual applicable-path check was then made directly. No stopped-task partial was accessed.

The following hashes bind the current files I read in full. Paths are relative to `/Users/sasha/rumor/plane-curve-listing-manuscript-2026-12-05`.

| File | Lines | SHA-256 |
| --- | ---: | --- |
| `affine.tex` | 271 | `703c63be60288bf3d9ec92b1e9dab1f46b1273f59ff5b701d7161301be50cb50` |
| `introduction.tex` | 136 | `52eb49173d8e5e34c5870d15bf1ffda0922ed62101bc39056cf9ced60b10c446` |
| `local-coefficient-lattice.tex` | 288 | `79e2143eef11892046bbbd8204f8a68a86afbc02759dbcf3c6278892a3aee80a` |
| `manuscript.tex` | 103 | `79da5b2eab1dcf141f7c3d4e22ec455ad5c3d1c4c11a5d7f5fa7c517c3f495b6` |
| `preliminaries.tex` | 230 | `7abb3389b76ccf0de2962fae350d12ebcccc9b95bde4d551cbbb2560059bb6c2` |
| `prime-bank.tex` | 161 | `27a8c441fa87ef532f08abf04a3b6bc81d7a401ff724919f8b602081a0023e2a` |
| `projective.tex` | 187 | `7b1d176fbba5b5b9428e73b0403426cb1051f463601a07ea90fbe91b2d261671` |
| `readout-and-scope.tex` | 293 | `be53a86fa7a5b7c22b8f31f13971453ad754e9686e1228557fc08d59e8cba7c5` |
| `references.tex` | 36 | `4e78c1d2e3e13bc5104b05bdb21f7a1f01a6a37f8840f76cde72b4260fb6478f` |

The current rendered/package artifacts were hash-recorded only:

- `manuscript.pdf`: 352,613 bytes; SHA-256 `20b334508004147098e1e9763e2651f38f61acd974eb1c459d618ae5a8c028ba`.
- `manuscript-source.zip`: 35,784 bytes; SHA-256 `2e60dfc720671d199f8c2208288ffb30e023b14ec7cc5492c40c5de1e38363f9`.
