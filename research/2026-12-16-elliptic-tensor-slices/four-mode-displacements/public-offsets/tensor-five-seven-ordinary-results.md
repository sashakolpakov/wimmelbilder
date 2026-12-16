# Degree-five and degree-seven diagonal sections on fresh ordinary balanced inputs

The degree-seven four-curve section split 10 of 12 new balanced semiprimes. The degree-five three-curve section also split 10 of 12 at the same four charts. Eight inputs split by both sections. Each section found two additional inputs. The primary count uses a proper coefficient-ideal gcd of some minor order at any chart or a proper gcd from an individual entry at the zero chart.

| Observable on the 12 moduli | Degree 5 | Degree 7 | Shared | Union |
| --- | ---: | ---: | ---: | ---: |
| Determinant on any chart | 6 | 2 | 2 | 6 |
| Common ideal of entries on any chart | 8 | 2 | 1 | 9 |
| Any order ideal on any chart | 9 | 10 | 8 | 11 |
| Any single entry on the zero chart | 5 | 5 | 3 | 7 |
| All order ideals and individual zero-chart entries | 10 | 10 | 8 | 12 |
| Every order ideal, row ideal and individual minor on every chart | 10 | 10 | 8 | 12 |

Degree seven alone split 62,879 = 227 × 277 and 71,959 = 227 × 317. Degree five alone split 62,059 = 229 × 271 and 89,951 = 293 × 307. Each section split all eight products where its two native Hasse ranks differed and two of four where they agreed. Those grade strata were opened after the full modulus-only readout. Degrees and genera differ between the sections, giving five individual minors per degree-five matrix and 19 per degree-seven matrix.

The 12 products range from 41,693 to 89,951. They were drawn without replacement from prime pairs in [173,346) via a public hash order. Both previous input panels (55 and 40) were disjoint from this one. The modulus-only input file was frozen at SHA-256 c1f613e4295c2ad6aa90278b0addfbd80fb64713ad14213510a6e447229409ac, before the solver ran. All ellipticity guards were units. Calculation continued through all four charts per section, recording unsuccessful and successful gcds. [Freeze rule](tensor-five-seven-ordinary-protocol.md) · [Input file](tensor-five-seven-ordinary.tsv) · [Generator](tensor-five-seven-ordinary-generate.py)

Using the same FLINT low-product series engine, degree five took 3.452 process CPU seconds and degree seven 5.064. Combined elapsed time under shared-host scheduling was 43.95 seconds. Independent verification took 3.804 process CPU seconds. It reconstructed all 192 native matrices, 1,248 entries and 2,304 individual native minor tests, checked every reported gcd and verified the 164 and 331 proper integer gcd witnesses respectively, counting repeated coordinates. [Blind solver](tensor-five-seven-ordinary.py) · [Per-input arithmetic and timing](tensor-five-seven-ordinary.jsonl) · [Factor-known grader](tensor-five-seven-ordinary-grade.py) · [Independent grade](tensor-five-seven-ordinary-grade.json)

Examining each of the four prewritten charts afterwards, just the rational chart c=1 gave 9 degree-five and 10 degree-seven individual-minor hits, with all 12 inputs in their union, using 0.332 and 0.483 process CPU seconds. With only the common order ideals, that chart gave eight per section and 11 in their union. The two quadratic charts each had the same corresponding counts on these twelve. This suggests a cheaper first pass worth checking on a different panel. Computing the rational chart in this experiment still expanded through degree gN−1. The four-chart timings and success rates are for the small dense controls.
