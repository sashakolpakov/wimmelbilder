# Fresh mathematical and expository review

6 December 2026. Reviewer: `/root/manuscript_fresh_mathematician_review`.

**Verdict: no substantive mathematical or expository revision is required.** The manuscript gives a detailed, coherent proof of its deterministic plane-curve point-listing results. A mathematician familiar with ordinary algebra and linear algebra, but not this method, can follow the constructions, completeness arguments, and bit-cost estimates. Its self-containment is relative to explicitly stated classical computational theorems; it does not reproduce their complete proofs. I recommend retaining the current text. One optional dependency clarification appears below and is not a condition of this verdict.

## Reading and limits

I checked for applicable `AGENTS.md` files in the manuscript directory and its ancestors through `/`; none was present. I read **all 1,705 lines of all nine current top-level TeX sources**, including the abstract, statements, proofs, application, scope section, and bibliography. The eight input directives account for the other eight sources. Historical versions were not substituted for current text.

I read the two reports named in the task as history: `manuscript-mathematician-exposition-audit-2026-12-06.md` and `manuscript-non-specialist-readability-review-2026-12-06.md`. Thus this review was not blind to prior verdicts, but those verdicts did not substitute for following the current argument. A separate narrow sub-review by `/root/manuscript_fresh_mathematician_review/imported_theorem_application_check` read the assigned technical sources and the full readout/application source and independently found no imported-theorem application gap.

This is a source-level review. I did not inspect rendered pages, certify a source-to-PDF build, or reassess historical priority. Neither reviewer browsed or newly revalidated primary papers. We checked their statements and applications as written, not their complete primary proofs. No builds, Git commands, source/factoring experiments, numerical experiments, or coefficient optimization were performed. Only this report was written. Two long report-writing calls were aborted before dispatch; absence of the file was checked before the bounded writes used here.

## Checks on the proof

**Statements and uniformity.** `manuscript.tex:42–51` distinguishes numerical degree, written coefficient length, binary bounds, and output cost. The sparse-to-dense qualification is explicit. The introduction distinguishes primitive projective representatives from affine integer pairs. Rational rather than geometric irreducibility is deliberate, and reducible inputs must use their individual component degrees. These are meaningful, visible qualifications.

**Prime bank.** `prime-bank.tex:12–72` removes content, preventing zero reduction, and proves coverage pointwise by a bounded nonzero derivative value. No good-reduction hypothesis for the entire curve or universally good prime is assumed. Lines 89–150 count all lifting levels and derive the one-linear-equation lifting rule. Euler's identity is used without dividing by the degree. The initial finite-field scan is paid because the primes have polynomial numerical size; `q <= pL` then controls the final number of classes.

**Local lattice.** `local-coefficient-lattice.tex:19–97` constructs the truncated graph and proves its uniqueness for every actual target by a divided difference. Projective denominators are units at the chosen prime. Lines 107–138 retain original-coordinate monomials, so translation does not silently change the height box. The congruence modulus `q^(t-i)` accounts for the power already supplied by the free parameter. Lines 156–204 give the kernel/index bound without assuming independent rows, then construct the basis with controlled intermediate lengths. Integer weights preserve an integral lattice and exact coefficient recovery. Lines 224–288 derive the LLL constant, explain `t=r-1`, use a strict integer cutoff, and prove that the auxiliary is not a multiple of the input. Monomial-order definitions now precede their first use.

**Unequal boxes.** `projective.tex:43–110` explicitly computes exponent sums and a finite `36/D` error, including degree one. The auxiliary degree grows polynomially with binary height and absorbs this error by an absolute factor. The cutoff is computed by integer powers, not a real oracle. Lines 140–161 charge dimensions, weights, all classes, readout, and sorting. `affine.tex:26–115` supplies the different weighted selection needed for the affine exponent. Its disjoint strips handle zero leading exponents and nonintegral endpoints. Lines 157–202 control upward rounding and all numerical auxiliary sizes. The narrow-side case at lines 254–261 separately handles an identically zero slice, which irreducibility forces to be a line with its full output paid.

**Readout.** `readout-and-scope.tex:11–116` finds an off-curve direction by a finite grid, obtains constant nonzero leading coefficients, proves the needed Gauss-lemma step and nonvanishing of the resultant, and gives a polynomial-bit interpolation algorithm. The constant leading coefficients prevent identically zero special fibres. Rational-root lengths, later specialization lengths, infinity, and return to the original coordinates are accounted for. Singular points lie in a finite intersection with a nonzero smaller-degree partial, and all remaining conditions are tested. Neither absolute irreducibility nor an additional Bezout complexity bound is needed.

**Application.** `readout-and-scope.tex:162–266` starts with supplied carrier and test data, covers lower-dimensional bounded polytopes, and constructs the congruence coset before invoking fixed-dimensional projection. Lines 268–282 correctly distinguish the weighted generating-function identity from an algorithm paying for cancellation, forgotten-coordinate multiplicities, and overlaps. Those limitations must remain.

## Substantial external theorems still imported

The listing-specific arguments are proved. The following classical results remain inputs, stated at the strength used. Reproducing their complete proofs would be unnecessary for the intended readership.

| Imported result | Hypotheses and guarantee | Application check |
| --- | --- | --- |
| Kannan–Bachem Hermite normal form | Nonsingular square integer basis; deterministic polynomial bit cost in dimensions and written entries, including unimodular transformations. | `preliminaries.tex:112–134` states this version. Congruence updates preserve full rank; `local-coefficient-lattice.tex:170–195` controls intermediate matrices and normalized entries through the accumulated index. |
| Lenstra–Lenstra–Lovász reduction | Full-rank integer lattice basis, parameter `3/4`, polynomial bit cost. | `preliminaries.tex:147–182` states the conditions. Integer scaling meets them. `local-coefficient-lattice.tex:232–243` derives the actual first-vector determinant bound; no shortest-vector oracle is assumed. |
| LLL univariate rational factorization and Kaltofen fixed-variable reduction | Nonzero rational polynomial; fixed number of variables; numerical degree and coefficient length charged; deterministic rational polynomial factors. Scalar integer prime factorization is excluded. | `preliminaries.tex:186–223` states these qualifications. Denominators/content are cleared by gcd arithmetic. Univariate factors supply resultant and fibre roots. Multivariate factorization is used for reducible inputs and the final application. |
| Rosser–Schoenfeld prime-interval estimate | The stated `pi(2M)-pi(M) > 3M/(5 log M)` for `M >= 20.5`, with natural logarithm. | `prime-bank.tex:54–72` chooses an admissible polynomial-size interval, proves it contains more than `K` primes, and pays for trial division throughout that interval. |
| Barvinok–Woods projection theorem | Supplied bounded rational polytope and integer linear projection in fixed dimensions; polynomial-time short rational generating function for the distinct image. | `readout-and-scope.tex:254–266` constructs this input and handles an affine offset by a monomial. This is confined to the optional application; neither point-listing theorem needs it. |

This table records statement-and-application review, not fresh validation of the complete primary proofs. Earlier point-counting and point-listing citations in the introduction are contextual. They are not additional black-box inputs. Prime coverage, smooth lifting, the coefficient lattice and index, local vanishing, monomial estimates, and finite intersection readout are proved here; no global determinant-method theorem or point-finding oracle is silently imported.

## Voice, notation, and optional clarification

The text explains the reasons for the prime bank, auxiliary degree, lattice, and weighted triangle before the calculations. Examples clarify distinctions used in the proof. Elementary reminders connect familiar mathematics with bit complexity without addressing the reader as a beginner. The voice is restrained and mathematical; research-log or agent-status terminology does not intrude into the argument.

A search for “standard,” “known,” “clearly,” “obviously,” “trivial,” “immediate,” “routine,” and “well-known” found only “known prime” at `local-coefficient-lattice.tex:4`, an input condition rather than a proof shortcut. The actual reading likewise found no substantial inference delegated to these words. Notation precedes substantive use; for instance, the affine text explicitly identifies `m_0` with the theorem's `Lambda`. Local reminders about determinants and leading monomials do not warrant a disruptive rewrite.

An optional addition after `preliminaries.tex:195–200` would make the dependency hierarchy still clearer:

> For the two listing theorems with irreducible input, only univariate rational factorization is needed. Multivariate factorization is used for reducible inputs and for the final bounded-search application.

This is accurate because irreducibility is an input hypothesis and the core readout uses resultants, univariate gcds, and rational roots. It repairs no gap. **No mandatory replacement text is proposed.** Expanding routine algebra or paraphrasing for its own sake would not improve the proof.

## Scope of the verdict

The result assessed is deterministic complete listing of bounded points on a **supplied plane curve** at the stated unequal-box bit costs. The application also starts from supplied carrier and test data. This report proves no factoring bound, source-acquisition law, or incidence estimate, and does not establish the separate `L_N[1/4]` objective.

## Current-source bindings

The hashes below were recorded before reading and checked again afterwards; they agree. Paths are relative to `/Users/sasha/rumor/plane-curve-listing-manuscript-2026-12-05`.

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

The manuscript, rendered and packaged artifacts, historical versions, and previous reviews were left untouched.
