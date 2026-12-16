# One million crossings between two powered curve traces

The degree-five curve section and its scale-three comparator each split 9 of 12 fresh balanced semiprimes of 53–68 bits. Eight splits were shared, and each scale had one exclusive split. The two single-center tests each split 2 of the 12. Across the three full-size cohorts and the four structured controls, every section product was a unit. The hard-challenge score remains **0/28** against the target of 12/28. [Frozen protocol](cm-five-million-crossing-protocol.md) · [Input manifest](cm-five-million-crossing-manifest.json)

| Input cohort | Inputs | Curve crossings | Scale-three crossings | Curve / comparator single-center splits | CPU seconds for both scales |
|---|---:|---:|---:|---:|---:|
| Previously solved controls | 28 | 0 | 0 | 0 / 0 | 17.10 |
| Hard challenges | 28 | 0 | 0 | 0 / 0 | 49.31 |
| Same-bit-length generated controls | 28 | 0 | 0 | 0 / 0 | 49.19 |
| Structured smooth-successor controls | 4 | 0 | 0 | 0 / 0 | 15.17 |
| Fresh balanced controls | 12 | 9 | 9 | 2 / 2 | 0.89 |
| Earlier small-36 calibration | 1 | 1 | 1 | 1 / 1 | 0.05 |

Centers 6 and 8 came from the earlier small-36 result. Every row used the same lifted exponent $(n^4-1)\operatorname{lcm}(1,\ldots,256)$ and positive multiples from 1 through 1,024 independently on each center. For each pair, the search tested agreement on the same or conjugate sheet by taking the norm to the base ring. The product tree covered 1,048,576 pairs and 2,097,152 signed tests per scale. On success it isolated the first proper-divisor address. The entire 101-input run took 131.70 CPU seconds and 1,254.45 wall seconds. All 356 center traces available from the earlier full-width quartic computation agreed with this solver's quadratic reduction. [Modulus-only solver](cm-five-million-crossing.py) · [Run driver](cm-five-million-crossing-panel.py) · [Raw rows](cm-five-million-crossing-rows.jsonl)

The two exclusive fresh successes had ordinary non-endpoint agreements on split sheets. On the curve scale, the indices $(427,18)$ gave the proper divisor **5,335,455,451** of **23,357,005,768,858,810,759**, with local order 2,736,131 at each center and at the agreement. At scale three, $(851,912)$ gave **9,666,392,129** dividing **151,614,831,070,871,859,667**, with local order 2,127,287. Independent modular powering reproduced each reported address and the gcd. The two scales together split 10 distinct fresh inputs, eight of which had no single-center success anywhere at this width. [Independent grader](cm-five-million-crossing-grade.py) · [All positive addresses, divisors and order checks](cm-five-million-crossing-grade.json)

On the calibration input, the curve matched at $(1,1)$ and scale three first matched at $(1,74)$. Both powered centers on the winning sheets had order 389 at both scales. Both single-center sweeps also reached the endpoint at multiple 389. The complete literal replay found 21,577 nonunit pair addresses at scale one and 16,158 at scale three. The tree recovered every address in both lists. Synthetic checks also covered one product containing different proper prime divisors in its two signs and a saturated product with no proper-divisor term. Four isolated command-line replays matched the literal search. [Exhaustive check](cm-five-million-crossing-check.py) · [Check results](cm-five-million-crossing-check.json)

At a split prime of the base quadratic field, the opposite-sheet comparison has a further restriction when the two quartic radicals have opposite square characters. One unit lies in the prime field and the other in the norm-one torus of its quadratic extension. Their common subgroup is $\{\pm1\}$, so a cross-sheet agreement in this case requires a scalar trace endpoint. The grader verified that restriction on the actual positive addresses.
