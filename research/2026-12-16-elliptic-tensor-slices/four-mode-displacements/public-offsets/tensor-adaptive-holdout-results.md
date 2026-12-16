# Adaptive prime-degree selection on a fresh ordinary holdout

A modulus-only choice of the prime degree split 16 of 16 ordinary balanced semiprimes. The fixed degree-five comparison split 12 of 16. On the first nonzero rational chart c=1 alone the counts were 16 and 10. All source guards were units. The 16 products were selected before running the solver, from 176 eligible unordered prime pairs in [101,211), using the stipulated unconditioned public hash order. Their bit lengths were 14–16. [Frozen protocol](tensor-adaptive-holdout-protocol.md) · [Blind inputs](tensor-adaptive-holdout.tsv) · [Input generator](tensor-adaptive-holdout-generate.py)

| Population and reading | Fixed degree 5 | Chosen degree | Shared | Chosen degree only | Fixed degree only |
| --- | ---: | ---: | ---: | ---: | ---: |
| Zero chart, including individual entries | 3 | 6 | 2 | 4 | 1 |
| Rational chart c=1, nested minors | 10 | 16 | 10 | 6 | 0 |
| Both rational charts | 12 | 16 | 12 | 4 | 0 |
| All four charts | 12 | 16 | 12 | 4 | 0 |
| Setup guard | 0 | 0 | 0 | 0 | 0 |

The four exclusive splits across the full experiment were 19,549 = 113 × 173, 30,929 = 157 × 197, 27,331 = 151 × 181 (degree seven), and 17,819 = 103 × 173 (degree eleven). Degrees 5, 7, 11 and 19 were selected on 6, 7, 1 and 2 inputs. The selection took 0.000096 process CPU seconds; the adaptive section took 3.144 seconds and the fixed section 1.220 seconds. Their c=1 calculations took 0.294 and 0.118 seconds respectively. All four charts ran for both methods on every input. These are substantially different numerical budgets even though the chart and compression policies were matched.

Independent reconstruction used sparse Cartier coefficients in each native characteristic and a Lagrange evaluation of every compressed determinant in its quadratic algebra. All 352 nested-minor gcds and all 338 individual zero-chart entry gcds agreed. This includes 121 proper gcd readings when repeated coordinates and the two policies are counted. The blinded calculation used the original choose and solve functions without modification, loaded from a hash-pinned source. [Blind solver wrapper](tensor-adaptive-holdout.py) · [Raw divisions and timings](tensor-adaptive-holdout.jsonl) · [Independent grade](tensor-adaptive-holdout-grade.json) · [Grader](tensor-adaptive-holdout-grade.py)

On c=1 the 16 adaptive successes and ten fixed-degree successes each included a proper minor at an order strictly greater than the smaller uncompressed native rank and at most the larger rank. The independent grade records the two Hasse ranks, both actual uncompressed ranks, both mixed ranks, and the witnessed separating orders. The six fixed-degree c=1 misses had five native rank pairs (1,1) and one (2,2). These incidence checks qualify the first-chart rank effect.

This experiment used dense series through degree gN−1. Its 16 complete numerical solves establish a small-input matched-control result. The large RSA panel still lacks a proper divisor from this section.
