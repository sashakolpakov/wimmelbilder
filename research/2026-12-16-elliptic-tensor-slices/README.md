# Elliptic and tensor slice benchmarks, 16 December 2026

The first five modulus-only searches were run on the same 28 historical RSA controls with supplied splits and the same 28 challenge inputs with no supplied splits. Each returned zero proper divisors on both panels under the budgets below. The qualification target on the hard panel is 12 of 28. The per-input table records the complete decimal input and the result for each search. It includes a row for every miss. [Challenge outcomes](challenge-outcomes.tsv) · [Build and verify the table](grade_challenges.py)

| Search | Budget per modulus | Historical controls split | Hard challenges split |
|---|---|---:|---:|
| Two-curve tensor power | Up to 64 binary prefix exponents, with a determinant, nine minors, nine coefficients and two matched single curves | 0/28 | 0/28 |
| Contiguous tensor powers | 512 consecutive powers from each of two public centers | 0/28 | 0/28 |
| Hessian orbit comparison | Two starts, four scalar preparations, both self and cross comparisons through depths 64 and 2,048 | 0/28 | 0/28 |
| Quadratic–cubic torsion cross-ratio | Six conjugates of the jointly normalized term, both single-curve axes, one full-order test and three scalar checks | 0/28 | 0/28 |
| Divided elliptic jet | Two public starts, 256 doublings per start, with all group denominators checked | 0/28 | 0/28 |

## Controls that split

- On three skew inputs generated to satisfy the prescribed degree-six congruence, the cross-ratio method found a proper divisor on all three at 446, 893 and 1,344 bits. The quadratic and cubic axes and all three scalar checks missed all three. The full-order test on the same jointly constructed element obtained every one of those factors. On the independently generated 96-case panel, the cross-ratio split zero, the full-order test split two, and the scalar checks split one. A separate grade with the known prime factors excludes every regular scalar center for the full coefficient test on all 28 historical inputs. Partial-sheet resultants on reducible local algebras remain a separate test. [All-center grade](four-mode-displacements/public-offsets/elliptic-sixth-cross-centers.json) · [Protocol](four-mode-displacements/public-offsets/elliptic-sixth-cross-protocol.md) · [Results and proof](four-mode-displacements/public-offsets/elliptic-sixth-cross-results.md) · [Cross-ratio grades](four-mode-displacements/public-offsets/elliptic-sixth-cross-grade.json)

- On a generated 96-input size ladder, the prefix search returned nine divisors, two on inputs missed by the two single-curve channels. On a separately seeded 96-input ladder the contiguous search split 19 inputs from the modulus center and 21 from the matched hash center. On three skew planted controls of 573, 1,005 and 1,421 bits the tensor split all three. The scalar comparator using base 2 and exponent \(N-1\) also split all three. [Protocol](four-mode-displacements/public-offsets/tensor-power-rank-protocol.md) · [Cohort and stage counts](four-mode-displacements/public-offsets/tensor-power-rank-summary.json) · [Planted-control grades](four-mode-displacements/public-offsets/tensor-power-rank-structured-grade.json)
- On 56 generated balanced controls the Hessian search, including guards and self comparisons, split 12 through depth 64 and 21 through depth 2,048. The two-control historical comparison in the original protocol was extended to every other historical input using the same two starts and four scalar preparations. The sealed files retain each stage and both self comparisons so a guard or self hit can be attributed separately. [Hessian results](four-mode-displacements/public-offsets/elliptic-hessian-orbit-results.md) · [Historical extension](four-mode-displacements/public-offsets/elliptic-hessian-historical.jsonl)
- On \(2627=37\cdot71\) the transported jet gave 71 after two doublings. The seed jet and all 256 ordinary group-operation guards were units. A sweep of 64 ordinary generated inputs found two splits on the point-operation guards, and none on the jet. The independent 16-input generated holdout yielded zero splits at either stage. [Jet proof and controls](cubic-reproducibility-audit/cm-class-two/zeta-transport.md) · [Direct grades](cubic-reproducibility-audit/cm-class-two/zeta-transport-grade.json)

## Larger tensors and size-matched balanced controls

The follow-up tested the same 28 hard challenges, the 28 historical controls with supplied factors and 28 new balanced semiprimes whose bit lengths exactly match the hard panel. The generator used only a seed, the target bit length, a fixed size band and independent primality checks. Both native primes in each new modulus were certified separately. The per-input table records the result of each full tensor and its controls. [84-input table](larger-tensor-outcomes.tsv) · [Table verification](grade_larger_tensors.py) · [Holdout protocol](four-mode-displacements/public-offsets/elliptic-large-balanced-protocol.md)

- Four independently moved Hessian sections split 3/8 controls in the 26-bit-prime band on the four-way test alone. The six cross-pairs found zero at six times the number of joint candidate equalities. A within-section return split a different input. The four-way search split 0/28 in each large panel. [Receipts, costs and proper divisors](four-mode-displacements/public-offsets/elliptic-hessian-four-results.md) · [Replay](four-mode-displacements/public-offsets/elliptic-hessian-four-replay.md)
- Four distinct CM two-torsion cubics gave five fourth-order-only splits on the 128-input small repeat and zero four-way hits on the independent 96-input size ladder. Every one of the 256 tested gcds was a unit on the three large panels. A forced rank-two family gave three skew positives. Four cubics with rational two-torsion gave balanced constructed positives at comparable prime sizes. The matched scalar exponent recovered the same divisors on these constructions. [Four-cubic comparisons and prime grades](four-mode-displacements/public-offsets/elliptic-four-curve-results.md) · [Rank-collapse proof](four-mode-displacements/public-offsets/elliptic-four-curve-family.md) · [Balanced-prime incidence bound for all moving small-height rational sections](four-mode-displacements/public-offsets/elliptic-four-rational-incidence.md)
- For four quadratic two-torsion axes, the chosen determinant had local ranks three and four on balanced constructed inputs of 940 and 2,170 bits. The solver found both factors. The 14 lower subsets, the two alternative full partitions, ordinary scalar controls and the capped ECM and Pollard tests missed both. One gcd with the product of the 1,728 written integer determinants recovered both divisors directly. This same product gave a unit on all 84 large benchmark inputs. [Rank and comparator grades](four-mode-displacements/public-offsets/four-elliptic-flattening-results.md)
- One quadratic, one cubic and one quintic elliptic torsion axis give a degree-30 joint ring with six matched proper subsets. The full test split 13 of 96 inputs on the ordinary size ladder (seven missed by all lower subsets) and two of two skew constructed inputs. It split zero of 28 in each of the three large panels. Native grading found a nonunit Euclidean pivot on every one of the 13 ordinary hits. The two skew constructed hits had a common-sheet zero at just one prime. [Protocol](four-mode-displacements/public-offsets/elliptic-thirty-protocol.md) · [Full and lower-dimensional grades](four-mode-displacements/public-offsets/elliptic-thirty-grade.json) · [Native order calculations](four-mode-displacements/public-offsets/elliptic-thirty-theory.md)
- A moving section gave an elliptic cubic resolvent with provably different rational two-torsion ranks at the two factors on all 84 high-size inputs. A single-point multiplier produced zero factors there. On the 96-input size ladder the tensor selected curves split 27 inputs and the matched hash selected curves split 29. For the preceding center scan at the integer square root of the input, a degree count bounds the number of possible partners in a balanced dyad by 29,184 after a fixed coefficient guard. [Moving-section protocol, arithmetic certificates and costs](four-mode-displacements/public-offsets/elliptic-four-pencil-results.md)
- In a separate diagnostic on the supplied factors, varying both the scalar center and relative scale inverted all 396 admissible local pairs on the degree-six axis. Of these, 264 at 20 historical prime factors had order outside the written seventh roots. The experiment measures exactly what a second parameter made accessible locally. [Inverse and numeric grade](four-mode-displacements/public-offsets/elliptic-sixth-cross-inverse.md)

## Folded sections and larger arities

- Combining two Hessian orientations in one scan split 269 of 480 generated controls. One explicit orientation split 203, and running both explicit orientations successively gave the same union of 269. The respective CPU totals were 17.63, 18.67 and 30.60 seconds. All three 28-input high-size panels remained at zero. [Measured splits and same-input comparisons](four-mode-displacements/public-offsets/elliptic-hessian-folded-results.md) · [Reproduction commands](four-mode-displacements/public-offsets/elliptic-hessian-orientations-replay.md)
- With equal product counts per side, arities 4, 6, 8, 12 and 20 split 69, 72, 69, 73 and 67 of the same 160 fresh ordinary controls. The union split 113. Five disjoint four-curve restarts on the same 20 initial points split 112 using 30.60 CPU seconds, against 33.86 seconds for varying arity. Across all arities the hard, historical and generated challenge-sized panels each yielded zero. The native grade includes a twenty-curve verified divisor that all four lower arities missed. [All per-arity outcomes and exact witness](four-mode-displacements/public-offsets/elliptic-higher-arity-results.md) · [Restart grade](four-mode-displacements/public-offsets/elliptic-higher-arity-restarts-grade.json)
- For the published four distinct-CM cubic power experiment, a splitting-field argument bounds the probability of any proper gcd on independent balanced primes by a negative power of their size. The argument covers adaptive choices from all fixed-arity rational cubic sections of subpower initial height, with bounded probe degree. The moving-point Hessian search has a different input law. [Proof and precise scope](four-mode-displacements/public-offsets/elliptic-bounded-tensor-incidence.md)

Normalizing each of twenty moved coordinates by its own initial value increased the split count from 67 to 94 on the 160-input holdout. The matched independently initialized scalar recurrence gave 94, and ordinary scalar powers gave 98. All four modes missed all three high-size panels. On one verified split the only proper tuple used fourteen moved curves. [Results and support certificate](four-mode-displacements/public-offsets/elliptic-twenty-normalized-results.md) · [Replay](four-mode-displacements/public-offsets/elliptic-twenty-normalized-replay.md)

## Moving the tensor coordinates and comparing genus-two projections

- Moving the exponent to either side of N by the integer square root of N gave zero four-way factors on the ordinary 96-input ladder. Moving the *center of the powered form* to nine nearby positions at that same scale gave three four-way hits on the ladder; all three also split on a proper subset. A matched hash-center neighborhood gave four four-way hits, one missed by all fourteen proper subsets. Neither center split any of the 84 large inputs. At the six previously successful balanced control powers one 1,041-bit modulus retained its 521-bit factor at all eighteen moved centers. The other five lost every tensor hit. Only the survivor had the fifth-power congruence on every translated grid value. [Matched controls, costs and direct replay](four-mode-displacements/public-offsets/elliptic-moving-section-results.md) · [Moving-exponent incidence bound](four-mode-displacements/public-offsets/elliptic-moving-exponent-lag.md)
- Moving both elliptic quotient images of one genus-two point split 43 of 160 ordinary controls, against 37 with crossed origins on the same curves. The prime-field checks reconstruct all 80 positive lifts. At much larger publicly written scalar indices, none of the three moves split any high-size input, and only five section witnesses occurred across the two arms at all three indices on the smaller holdout. [Original section and large-index comparisons](four-mode-displacements/public-offsets/bielliptic-theta-results.md)
- Comparing squared ordinates on the two quotients split 53/160 with the original paired origins, 56/160 with crossed origins, and 80/160 with one quotient curve. All three high-size panels gave zero. The independent grade checks 648 native affine grids and all 606 registered horizontal incidences used to grade the selectors. [Horizontal-ordinate pairings and discriminant selectors](four-mode-displacements/public-offsets/bielliptic-horizontal-results.md) · [Replay](four-mode-displacements/public-offsets/bielliptic-horizontal-replay.md)
- Moving to a second nonbacktracking Richelot isogeny increased the section hits from nine to twelve on the 96-input ladder. The historical, hard and matched balanced panels all gave zero. For the registered pencil, fifteen linear and fifteen degree-twelve integer conditions describe the whole menu. On the 56 known historical primes, 19 to 44 local parameters were eligible. [Isogenies, prime-field census and all registered receipts](four-mode-displacements/public-offsets/genus-two-richelot-sections.md)

## Conjugate point sections at a Jacobi-selected prime

The modulus-only Jacobi pilot gives four actual points on the selected elliptic row at one hidden prime and zero at its partner. Directly checking 2,048 successive multiples on each of two elliptic trajectories split 0 of 160 ordinary controls. Grading over disclosed fields found an accessible target on 113 and 97 of those inputs respectively. The earliest accessible indices were 17,311 and 97,188. All three 28-input high-size panels had zero splits. [Curve definitions, subgroup tests and timing](four-mode-displacements/public-offsets/bielliptic-prescribed-row-results.md)

Comparing two elliptic coordinates after dividing the twist coordinate by D split 74/160 ordinary inputs across starts 1 and N. The same tables without that rescaling split 63/160. Exact replay of every native search found 397 regular pairs in the registered coordinates, all at the prime selected by the Jacobi construction. There were zero hits on the 28 hard, 28 historical and 28 random challenge-sized controls. [Same-parity comparison, per-size scores and receipt](four-mode-displacements/public-offsets/bielliptic-eigen-cross-results.md)

On the same curve two opposite-parity sections split 1/160 and 2/160. Comparing the abscissa sums of two and four moving curves to a polynomial of quadratic conjugate targets split 18 and 19 of the 160 ordinary controls, with 20 splits at matched hash locations. All three high panels had zero hits across these searches, despite modulus-only certification of 256 distinct local abscissas at the selected prime and zero at its partner on every high input. [Conjugate target counts and curve comparators](four-mode-displacements/public-offsets/bielliptic-conjugate-multisection-results.md) · [Opposite-parity point verification](four-mode-displacements/public-offsets/bielliptic-conjugate-opposite-independent-grade.md)

The baby-step giant-step search covers both signs of the target on the same prescribed row. Across two elliptic origins it split 19 of the 160 small controls. Two scalar intervals split 10 at the same numerical cap, and a scalar portfolio given the elliptic per-input CPU allowance split 25. All three 28-input large panels returned zero. The small panel was reused after its direct search was graded. [Window coverage, split counts and matched costs](four-mode-displacements/public-offsets/bielliptic-prescribed-bsgs-results.md)

## Formal coefficients on sections of elliptic products

On the common abscissa of three elliptic curves, multiplying their ordinates and canceling the repeated branch factor gives the genus-two curve Y²=1−x⁵. Its Jacobian is absolutely simple. A numerical coefficient determinant split all 40 inputs chosen for the predicted rank difference. The entire panel had 55 inputs, including all seven eligible cases with both primes 1 mod 5 and eight cases with neither prime 1. The determinant split 46/55; 31 split only at the genus-two determinant relative to the three constituent curves, and each source curve was ordinary over both primes on those 31. [Construction, exact finite arithmetic, arity and hypotheses](four-mode-displacements/public-offsets/tensor-three-cyclotomic-results.md) · [Independent native verification](four-mode-displacements/public-offsets/tensor-diagonal-native-audit.md)

On a 40-input repeat selected modulo 6, sharing three moduli with the 55-input panel, the determinant split 16 inputs and the first-row gcd split 22; their union split 32. A fixed portfolio of elliptic scalar coefficients at j=0 and j=1728 split 35 on that panel, and 43 on the first panel where the matching genus-two union split 52. Thirteen of the 16 repeat determinant successes were missed by all three constituent elliptic curves. The two-model scalar portfolio beat the genus-two union on the repeat by eight exclusive inputs to five. The fixed-arc and matched-CPU scalar portfolios agreed on every split across both panels. The same 40 inputs applied to a different pair of non-CM elliptic source curves gave 25 determinant splits. In that experiment, a simpler elliptic quotient returned the identical numerical gcd on every arc. [Matched-cost portfolio](four-mode-displacements/public-offsets/tensor-diagonal-cm-portfolio-results.md) · [Two-curve and genus-one formal controls](four-mode-displacements/public-offsets/cm-formal-section-results.md)

Two independent random quadratic charts and the unshifted first-row gcd imply an asymptotic split-probability lower bound of 13/32 on prime pairs sampled independently in a common growing dyadic interval, conditional on actually computing the specified matrix entries. The required series precision grows in proportion to N. On the large 28+28+28 benchmark panels the degree-32 formal chart was certified zero. The deep coefficient was unevaluated. The residue of N mod 5 forces the unshifted determinant to zero on 19 of the hard challenges and the first row to zero on 15. Disclosed-factor grading classified 11/28 historical and 15/28 matched balanced inputs as candidates for one of the proved conditions. All counts of verified hard challenge splits remain zero. [Large-input status and conditional classifications](four-mode-displacements/public-offsets/tensor-three-cyclotomic-size-grade.json) · [Odd-degree unshifted criteria](four-mode-displacements/public-offsets/tensor-cyclotomic-zero-chart.md)

The CM-guided construction also formed two actual source quartics at the 84 large moduli. Prime-field grading and the Jacobi selector supply the geometric distinction; the formal series certificate remains subject to the same degree cost. At small inputs the second column's bottom register gave a proper divisor in all 104 charts across the 26 constructed inputs; fourteen other inputs gave a setup factor. [CM construction and local checks](four-mode-displacements/public-offsets/cm-two-quartics-results.md)

## Prime-degree cyclotomic sections and their minors

On 16 fresh ordinary semiprimes from a public, unstratified draw, the first prime degree with negative quadratic character split 16/16. Fixed degree five split 12/16 on the same inputs, with the same chart program and nested-minor convention. All 16 setup guards were units. At the single rational chart c=1 the counts were 16/16 and 10/16, respectively. Full solver CPU was 3.144 seconds at the chosen degrees and 1.220 seconds at degree five. The inputs were 14–16 bits. A retrospective fixed-degree run with 256 fresh mixers recovered the four earlier misses within their original adaptive CPU budgets; the same-seed identity matrix also recovered all four. Using integer Smith invariants in place of random projection measured true numerical rank differences on 16/16 adaptive inputs and 10/16 fixed-degree inputs at c=1, with zero identity hits. The original chart comparison therefore establishes a difference in native rank readouts but does not demonstrate an equal-work factoring advantage. [Smith-form grade](four-mode-displacements/public-offsets/tensor-adaptive-smith-grade.json) [Cached-mix controls](four-mode-displacements/public-offsets/tensor-fixed5-cached-mix-results.md) · [Frozen holdout and independent verification](four-mode-displacements/public-offsets/tensor-adaptive-holdout-results.md)

On a separate 12-input ordinary balanced draw, fixed degrees five and seven each split 10/12, with eight shared and two exclusive splits per section. The adaptive policy later split all 12 on that same cohort. On the earlier mod-6-stratified 40, the degree-seven determinantal ideals split 25/33 where all four original elliptic sources were smooth. The constituent source and norm controls split 3/33. The same section has a three-source presentation. [Ordinary degree comparison](four-mode-displacements/public-offsets/tensor-five-seven-ordinary-results.md) · [Historical controls and source comparison](four-mode-displacements/public-offsets/tensor-four-cyclotomic-results.md)

On 28 hard RSA challenges, 28 historical RSA controls, and 28 fresh size-matched controls, the public selector certified different native Cartier ranks and a unit source guard on every modulus. These 84 records contain the chosen degree, the public rank certificates, the status of the high coefficient, and the actual proper-divisor score, which was 0/28 on each panel. The deep numerical matrices were unevaluated at those sizes. The Lucas comparator using the same selected discriminants actually made 18,480 gcd tests on each large panel and returned no factor. It split 15/16 small holdouts in 0.017 process CPU seconds. [Individual high-input register](prime-section-challenges.tsv) · [Public selection and computational scope](four-mode-displacements/public-offsets/tensor-adaptive-prime-section-results.md)

On the same 84 large inputs, the two short-prefix solvers evaluated actual coefficients and found zero proper divisors. At c=1 the cap was 4,096 coefficients per input; at c=floor(sqrt(N)) it was 256. Each solver also tested the full matrix determinant at every admissible dyadic height. Each split all 16 small holdouts. An independent exact rational recurrence verified the fixed-chart coefficient hashes and dyadic determinants; an independent Newton expansion verified their moving-chart counterparts. Across all 100 moduli the fixed-chart Newton computation cost 135.183 process CPU seconds and the independent recurrence cost 8.538 seconds; all 409,600 coefficients agreed by complete-vector hashes, as did all 1,110 determinant gcds. On the moving chart all 25,600 coefficients and 710 determinant gcds were checked independently. The high-input register records both caps, determinant counts and results separately from the unevaluated full-height matrix. [Bounds and protocols](four-mode-displacements/public-offsets/tensor-adaptive-low-index-results.md) · [Fixed-chart replay](four-mode-displacements/public-offsets/tensor-adaptive-low-index-replay.json) · [Moving-chart replay](four-mode-displacements/public-offsets/tensor-adaptive-moving-prefix-replay.json)

At most five specified zero-chart central binomial coefficients of the two fixed degrees would yield a proper divisor on 16/28 historical and 12/28 size-matched controls according to a separate grading calculation using the disclosed factors. Their full numerical values were unevaluated. [Per-index grading and scope](four-mode-displacements/public-offsets/tensor-zero-chart-five-gcd-grade.json)

From the benchmark root, run `python3 grade_prime_sections.py` to regenerate the high-input register and audit the finite splits. For a full holdout replay run the two generate/solve/grade triples from `four-mode-displacements/public-offsets`, using Python 3 and python-flint. For the historical four-curve raw output, invoke `python3 tensor-four-cyclotomic.py --out tensor-four-cyclotomic-blind.jsonl`, then `python3 tensor-three-seventh-control.py`, `python3 tensor-four-cyclotomic-grade.py` and `python3 tensor-four-cyclotomic-additional-grade.py`. Fresh runs change the embedded CPU measurements and the SHA-256 of raw files containing timings. [Minor grades](four-mode-displacements/public-offsets/tensor-cartier-minors-results.md)

## Replay

The solvers use the public modulus, curve specifications and declared seeds. The tensor, Hessian and jet solvers are callable without the known-factor grading key. The complete historical grading key and generated-control keys are included for the independent graders. Python with python-flint is required for the arithmetic replays. The Hessian and structured tensor grading scripts use PARI/GP. Regenerating the structured tensor inputs also uses SymPy. Work in a scratch copy when rerunning scripts that overwrite receipts.

From this directory, check the archived file digests and reproduce the cross-method table with the following commands.

```sh
shasum -a 256 -c SHA256SUMS
python3 grade_challenges.py
python3 grade_larger_tensors.py
```

For a Hessian replay, or to rerun the rank solver without overwriting its original rows, use the following commands from the package root. Choose unused output paths for the rank drivers. Regenerate the jet grade in a scratch copy.

```sh
cd four-mode-displacements/public-offsets
python3 replay.py --id 018-03
python3 tensor-power-rank-slices.py user-rsa-28-decimals.tsv rank-prefix-rerun.jsonl
python3 tensor-power-rank-sweep.py user-rsa-28-decimals.tsv rank-sweep-rerun.jsonl
python3 elliptic-sixth-cross.py user-rsa-28-decimals.tsv cross-rerun.jsonl
python3 elliptic-sixth-cross-grade.py
python3 elliptic-sixth-cross-centers.py
python3 elliptic-hessian-historical.py
python3 elliptic-four-curve.py user-rsa-28-decimals.tsv four-cubic-rerun.jsonl
python3 elliptic-four-balanced-power.py elliptic-large-balanced.tsv rational-four-rerun.jsonl
python3 elliptic-thirty-run.py elliptic-large-balanced.tsv degree-thirty-rerun.jsonl
python3 elliptic-hessian-four.py --selftest
cd ../../cubic-reproducibility-audit/cm-class-two
python3 zeta-transport-panel.py small hard historical ordinary holdout
python3 zeta-transport-grade.py
```

To replay the conjugate section runs from the package root, use a scratch copy and a Python environment with python-flint. The native graders additionally use PARI/GP.

```sh
cd four-mode-displacements/public-offsets
for group in holdout known matched hard; do
  python3 bielliptic-prescribed-row.py "$group"
  python3 bielliptic-eigen-cross.py "$group" > "bielliptic-eigen-cross-$group.jsonl"
  python3 bielliptic-conjugate-opposite.py "$group"
  python3 bielliptic-conjugate-opposite-grade.py "$group"
  python3 bielliptic-conjugate-multisection.py "$group"
  python3 bielliptic-prescribed-bsgs.py "$group"
  python3 bielliptic-prescribed-cpu.py "$group"
done
python3 bielliptic-prescribed-row-grade.py
python3 bielliptic-eigen-cross-grade.py
python3 bielliptic-conjugate-opposite-grade.py toy
python3 bielliptic-conjugate-opposite-inertia.py
python3 bielliptic-conjugate-multisection-grade.py
python3 bielliptic-prescribed-bsgs-grade.py
```

For the numerical coefficient panels the following commands use a scratch copy of the package and the same Python environment. The two holdout repeats have complete receipts from the optimized evaluator. The two-curve experiment also includes the completed unoptimized run; its numerical outputs agreed on all 160 arcs. The three-curve holdout is reported at this checkpoint using its complete optimized run. Both implementations are included for replay.

```sh
cd four-mode-displacements/public-offsets
python3 cm-formal-section.py
python3 cm-formal-section-independent-grade.py
python3 tensor-diagonal-cartier.py
python3 tensor-three-cyclotomic.py
python3 cm-two-quartics.py
python3 cm-two-quartics-grade.py
python3 cm-two-quartics-pari-grade.py
python3 tensor-diagonal-fast.py timings
python3 tensor-diagonal-fast.py synthesis
python3 tensor-diagonal-fast.py middle
python3 tensor-diagonal-fast-repeat.py
python3 tensor-diagonal-cartier-native-grade.py first
python3 tensor-diagonal-cartier-native-grade.py differential
python3 tensor-diagonal-cartier-native-grade.py three-mixed
python3 tensor-diagonal-cartier-native-grade.py repeat --fast
python3 tensor-diagonal-cartier-native-grade.py three-repeat --fast
python3 tensor-diagonal-fast-native-grade.py
python3 tensor-diagonal-cm-portfolio.py mixed
python3 tensor-diagonal-cm-portfolio.py repeat
python3 tensor-diagonal-cm-portfolio-grade.py
python3 tensor-three-cyclotomic-size-grade.py
```

The stage timings in the sealed files belong to the original runs. The public Hessian helper contains the same four arithmetic functions exercised by the original solver. All 108 available previously recorded hard and historical jet seeds are included for direct comparison.

## Gaussian period and five-curve CM scalar searches

All three searches took a decimal modulus as their sole arithmetic input. Each selected polynomial was tested at all 8,193 integer addresses centered on zero and all 8,193 centered on the integer square root of the modulus. The table counts inputs with verified proper divisors. A dash indicates an untested cohort.

| Search | Structured period controls | Ordinary small controls | Historical RSA controls | Independent size-matched controls | Corrected challenges |
|---|---:|---:|---:|---:|---:|
| Fixed conductor 313 | 3/3 | — | 0/28 | 0/28 | 0/28 |
| One input-selected conductor | 2/3 | — | 0/28 | 0/28 | 0/28 |
| Squared differences of five CM j-values | — | 0/96 | 0/28 | 0/28 | 0/28 |

The fixed conductor yielded a whole-modulus degree-eight block on each structured control. Its capped progression comparator split all three as well. All 84 large inputs failed its necessary subgroup test. The adaptive search chose an eligible arm on all 84, with zero whole-modulus zeros or proper scalar gcds. On the structured input 13,839,949,801 it found the divisor 114,553 at conductor 73 and address 1,708; the capped progression missed. [Fixed protocol](four-mode-displacements/public-offsets/conductor-313-scalar-acquisition-protocol.md) · [Fixed per-input receipt](four-mode-displacements/public-offsets/conductor-313-scalar-acquisition.json) · [Adaptive protocol](four-mode-displacements/public-offsets/adaptive-period-arm-acquisition-protocol.md) · [Adaptive per-input receipt](four-mode-displacements/public-offsets/adaptive-period-arm-acquisition.json)

The CM family used the five roots of a Hilbert class polynomial and the ten unordered pairs of their j-values. The unary polynomial and signed-difference comparator also returned zero splits on all four tested cohorts. The public class-group action explains why each eligible unary root supplies two eligible unordered pairs. The separate period census enumerates a necessary subgroup condition on all 84 large inputs and compares it with actual orders on the 56 known controls. The retrospective grade publishes per-input counts and products. Regenerating it requires the separate historical and generated factor fixtures at the paths documented in its source. [CM results and proof](four-mode-displacements/public-offsets/cm-class-five-j-pair-section-results.md) · [Period census and retrospective grade](four-mode-displacements/public-offsets/small-degree-period-incidence.md)

The three arithmetic replays use Python with python-flint. The CM replay also calls PARI/GP. Run the scripts in a scratch copy to preserve the sealed JSON receipts, which include timings and isolation metadata. [Fixed-conductor solver](four-mode-displacements/public-offsets/conductor-313-scalar-acquisition.py) · [Adaptive solver](four-mode-displacements/public-offsets/adaptive-period-arm-acquisition.py) · [CM solver](four-mode-displacements/public-offsets/cm-class-five-j-pair-section.py) · [Modulus-only census](four-mode-displacements/public-offsets/small-degree-period-arm-census.py)

## Eight-curve sums along a horizontal two-isogeny cycle

The class-number-17 pilot compiled 17 distinct CM curve positions from each decimal modulus. It summed doubled-point abscissas from four reflected pairs, giving 70 choices of eight curves. Each input received 1,147,020 subset/address comparisons over the same two scalar windows, alongside the original j-coordinate section and four unary comparisons.

| Input | Bits | Verified tensor splits | Whole-modulus zeros |
|---|---:|---:|---:|
| One ordinary small control | 48 | 0/1 | 0 |
| One independent size-matched control | 928 | 0/1 | 0 |
| One corrected challenge | 928 | 0/1 | 0 |

For both coordinate systems, each input gave 1,190 distinct values over each native algebraic closure. The 70 subsets centered on the fixed vertex of an inert reflection have rational values. A separate isolated process reconstructed the complete three-input search from the decimals, with all six policies clear throughout. [Horizontal compiler and single-scalar comparison](four-mode-displacements/public-offsets/cm-horizontal-orbit-section-results.md) · [Eight-curve window results](four-mode-displacements/public-offsets/cm-horizontal-eight-curve-window-results.md) · [Sealed per-input window receipt](four-mode-displacements/public-offsets/cm-horizontal-eight-curve-window.json)

Post-run grading on the two known controls found 70 doubled targets on one native prime and zero on the other. The original-coordinate targets and doubled-coordinate targets were disjoint. On the 928-bit matched control a common uniform translation of both windows had log-base-two success probability about −443.4 for the doubled coordinate, or −442.4 for either coordinate. The challenge row retains only its public squarefreeness result. [Retrospective counts and public projection](four-mode-displacements/public-offsets/cm-horizontal-eight-curve-local-grade.md)

## Prospective common translations and a moving right-hand section

The 48-bit control split at 9 of 64 fresh shifts under one or both eight-curve sections. All four unary comparisons missed those nine shifts. The exact prior either-section probability of 20.69% predicts 13.24 hits, with an exact two-sided binomial p-value of .219 for the observed nine. All six methods cleared both shifts on each of the two 928-bit inputs. [Per-shift probabilities, exact divisor and timings](four-mode-displacements/public-offsets/cm-horizontal-translation-repeat-results.md)

| Modulus-only search | Ordinary 48-bit control | Independent 928-bit control | 928-bit challenge |
|---|---:|---:|---:|
| Eight-curve sums on fresh common translations, input split | 1/1 | 0/1 | 0/1 |
| Eight moving right curves against eight left curves, input split | 0/1 | 0/1 | 0/1 |

The cross-center experiment tested every one of 16,386 parameter values on all three inputs. Its doubled section had 63 eligible scalar addresses on the small active prime and 77 on the matched active prime. The earlier single-scalar experiment had 70 on each. [Cross-center benchmark](four-mode-displacements/public-offsets/cm-horizontal-cross-center-results.md) · [Native preimage counts](four-mode-displacements/public-offsets/cm-horizontal-cross-preimage-grade.md)

## Supplied historical controls on the eight-curve sections

RSA-100, RSA-250 and RSA-896 each completed the original windows and the first frozen SHA-256 translation. The eight-curve original and doubled sections and all four unary comparisons yielded **0/3 historical input splits**. All 72 policy/window records cleared with no whole-modulus gcd. [Exact decimals, timings and per-input results](four-mode-displacements/public-offsets/cm-horizontal-historical-three-results.md)

## Critical reciprocal sums on hard controls

Four modulus-only searches finished on all 28 size-matched hard controls and each scored 0/28. The original odd-product search had previously scored 0/28 on the corrected challenge cohort. The all-harmonic, elliptic-slope and winding repeats ran on the controls only. The plan records the arithmetic work, replay instructions and the condition a new section must meet. [Scoped PLAN.md](ordinary-critical/PLAN.md) · [Derivation and sealed control receipts](four-mode-displacements/public-offsets/ordinary-critical-hard-control-results.md)

The moving square of the elliptic sum and difference covered the full translation interval through the fifth root of each modulus. It scored **0/28** on the size-matched controls. The two prime assignments yielded 224 and 448 certified intervals, with zero integer roots. The challenge score remains 0/28 from the earlier original search. The moving-square test has yet to run on the challenges. [Moving-square results and coverage](four-mode-displacements/public-offsets/ordinary-critical-moving-square-results.md) · [Replay and next section criterion](ordinary-critical/PLAN.md#moving-a-squared-elliptic-section)

The tensor, tangent and linked-torsor sections each scored 0/28 on the generated controls. The signed-difference section also certified a lower bound of 32,896 on both relative-sign point orders at both primes for every input. The ten-hour experiment has a separate timestamped launch report. [Frozen designs, aggregate results and reproduction commands](four-mode-displacements/public-offsets/matched-section-replay.md) · [Scoped plan](ordinary-critical/PLAN.md#frozen-tensor-and-torsor-sections)
