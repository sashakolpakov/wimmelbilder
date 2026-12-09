# Independent review of the nonmonic raw-norm listing theorem

Date: 2026-12-06. Reviewer: independent `raw_norm_listing_fresh_review` agent, with no derivation or authoring role in the subject proof.

**Verdict: PASS.** I read the entire frozen subject, all three prerequisite notes below, and the relevant primary Evertse definitions and theorem. No required mathematical correction was found. This is an ordinary mathematical correctness review, not a formal verification or an implementation test.

## Exact reviewed files

| File | SHA-256 | Bytes |
| --- | --- | ---: |
| [Subject proof](nonmonic-raw-norm-complete-listing-2026-12-06.md) | `e1b1f7049d6cf2173ab3dcff2f4a4cf28351239fce307400fad483dbef290d81` | 19662 |
| [Exact box listing](exact-norm-listing-in-coefficient-boxes-2026-12-05.md) | `0d630c2c593f898cc3b7e7501e9c6afc52f3c61130823f99655d54e5903670ac` | 10240 |
| [Norm-form count](higher-degree-norm-pencils-and-small-value-count-2026-12-05.md) | `2def2c5e50bbbfb01372c4d405d8c4e6b9c16db68e8677c79275f7f5a8d59cda` | 11298 |
| [Real coefficient height](coefficient-height-from-real-place-constraints-2026-12-05.md) | `7f2bad6e8212d7e1c0f0c427d6c8b60ba45668bf10e550bd49c50dba5e4fe9eb` | 8795 |

## Correctness checks

1. **Normalization, signs, content, and degree drops.** The formal-degree Sylvester determinant equals `A_f^t Norm(P_c)`. Its identity on the open set with nonzero top coefficient extends polynomially to every coefficient vector. For actual degree `s`, the retained factor is exactly `A_f^(t-s)`, and positive content `h` contributes `h^t`. Negative leading coefficients remain consistent with the stated resultant convention. At `r=2`, the raw form evaluated at `(a,-b)` is exactly `F(a,b)`, including `b=0`; no `A_f^(d-1)` inflation is needed. These assertions do not require the represented element to be integral.

2. **Integer lower bounds and dyadic faces.** The bound `|P_c(alpha)| >= mu` uses a nonzero *integer* raw norm only at nonzero integer coefficient vectors. No such lower bound is assumed on arbitrary real vectors. The uniform upper bound and approximation error remain valid on the whole real box. The leading-coefficient term in `mu` and in both face comparisons is present. The bin inequalities give complete coverage at threshold equalities and the stated `16^d,16^e` relaxation. Faces discarded near simultaneous zero evaluations contain no nonzero integer candidate; the origin is also discarded.

3. **Enumeration and written cost.** Polynomially many threshold hyperplanes give `S^O(r)` sign faces and exact rational feasibility work. Clearing denominators converts strict rows correctly on integer points. Nonsingularity of the supplied lattice basis preserves boundedness and injectivity. Bisection in the original coefficient coordinates charges every failed child and every kept empty face; disjoint sign faces prevent duplicated candidate charges. Padded determinants evaluate the form in polynomial bit cost without expanding a potentially large multivariate form. Dense degrees, precision, coefficient lengths, products, and lattice data all remain within the stated input accounting.

4. **Primary count and nondegeneracy.** I directly read Evertse's definition (1.2), condition (1.4), and Theorem 1, printed pp. 338–340. A nonzero rational prefactor producing integral coefficients is allowed; no primitive-content or integral-basis requirement occurs. The theorem counts all integer vectors. The subject's power-span argument excludes every nontrivial subfield when `d >= 2r`, which is stronger than required. The two-alternative product argument therefore applies to the raw forms and raw budgets, including duplicated polynomials. [Evertse, *On the norm form inequality*](https://publi.math.unideb.hu/paper/592/download/10_5486_PMD_2000_2325.pdf)

5. **Quarter-scale application and actual-degree strata.** The slack contributes `D log 16` to the logarithmic budget, and each term in (15), as well as `r log S`, is `o(Q_N)` in the stated fixed or growing dimension ranges. Duplicating one polynomial supplies a valid one-field count; extra polynomial-bit acceptance tests need no additional degree assumption. For ordinary resultants, the sign-restricted actual-degree strata retain the required zero-coordinate equalities. When lattice feasibility is performed in the original `r` variables, its cost is still absorbed in `S^O(r)`. The constant stratum has `|c_0|^D <= A_0 B_0` and satisfies the same quarter-scale bound.

6. **Optional height-free statement.** This section explicitly requires pairwise coprimality over the rationals, excluding scalar multiples; it does not import the duplicate-input permission from the box theorem. The product discriminant includes the factor `L^(2D-2)`, giving the stated separation `L^(-(D-1))(2R)^(-(J-1))`. The interpolation bound includes the corresponding leading-coefficient factor and has polynomial written length. The converse real family has the stated decay, including fixed nonmonic multipliers. Its rational perturbations imply no integer unboundedness. Once this height applies, selecting a single sufficiently high-degree form and testing the other forms is complete. The zero vector and optional lattice membership are accounted for separately.

## Scope retained

The theorem acquires a deterministic listing for supplied forms and bounds, and optionally a computable coefficient cap. It proves no density of useful listed atoms, rational-side acceptance lower bound, marked square-kernel probability, field-source law, or all-input `L_N[1/4]` factoring result. The missing joint useful-root probability remains open.

Only the four local texts and the cited primary Evertse statements were read for this review. Root-isolation and integer-feasibility primitives were checked as used in the prerequisite listing; this review does not claim a fresh complete audit of their underlying papers. No subject edits, source or factoring instances, builds, or Git operations were performed.
