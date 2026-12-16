# Elliptic and tensor slice benchmarks, 16 December 2026

Four modulus-only searches were run on the same 28 historical RSA controls with supplied splits and the same 28 challenge inputs with no supplied splits. Each returned zero proper divisors on both panels under the budgets below. The qualification target on the hard panel is 12 of 28. The per-input table records the complete decimal input and the result for each search. It includes a row for every miss. [Challenge outcomes](challenge-outcomes.tsv) · [Build and verify the table](grade_challenges.py)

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

## Replay

The solvers use the public modulus, curve specifications and declared seeds. The tensor, Hessian and jet solvers are callable without the known-factor grading key. The complete historical grading key and generated-control keys are included for the independent graders. Python with python-flint is required for the arithmetic replays. The Hessian and structured tensor grading scripts use PARI/GP. Regenerating the structured tensor inputs also uses SymPy. Work in a scratch copy when rerunning scripts that overwrite receipts.

From this directory, check the archived file digests and reproduce the cross-method table with the following commands.

```sh
shasum -a 256 -c SHA256SUMS
python3 grade_challenges.py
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
cd ../../cubic-reproducibility-audit/cm-class-two
python3 zeta-transport-panel.py small hard historical ordinary holdout
python3 zeta-transport-grade.py
```

The stage timings in the sealed files belong to the original runs. The public Hessian helper contains the same four arithmetic functions exercised by the original solver. All 108 available previously recorded hard and historical jet seeds are included for direct comparison.
