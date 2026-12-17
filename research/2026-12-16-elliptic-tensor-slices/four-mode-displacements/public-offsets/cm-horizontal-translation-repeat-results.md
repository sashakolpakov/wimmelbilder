# Prospective repeat with common random translations

Given only the 48-bit decimal modulus 164099891589967, the original and doubled eight-curve sections returned a divisor on 9 of 64 fresh shifts. All four unary comparators missed both full windows on those nine shifts. The unary pair traces found the same divisor on three additional shifts. The two 928-bit inputs each completed both requested shifts, with zero proper or whole-modulus gcds. [Frozen protocol](cm-horizontal-translation-repeat-protocol.md) · [Discovery program](cm-horizontal-translation-repeat.py) · [Complete per-shift records](cm-horizontal-translation-repeat.json)

| Input | Completed shifts | Base unary original / doubled | Pair-trace unary original / doubled | Eight-curve original / doubled / either | Duration |
|---|---:|---:|---:|---:|---:|
| fresh-24-00, 48 bits | 64/64 | 0 / 0 | 1 / 2 | 4 / 6 / 9 | 13.57 s |
| matched-hard-0, 928 bits | 2/2 | 0 / 0 | 0 / 0 | 0 / 0 / 0 | 15.55 s |
| hard-0, 928 bits | 2/2 | 0 / 0 | 0 / 0 | 0 / 0 / 0 | 16.43 s |

Each entry counts shifts with at least one verified proper divisor. All methods shared both 8,193-address windows on every shift. Original and doubled eight-curve hits overlapped on trial 33. Across all methods there was one distinct returned divisor and zero whole-modulus zeros.

On trial 6 the shared offset was 85099912170036. At offset plus the integer square root plus 675, the actual address was 85099924980858. The doubled pair traces indexed 2, 3, 6 and 7 gave gcd **10171901**. The other five policies gave gcd one everywhere on both windows of this shift. Integer division gives **164099891589967 = 10171901 × 16132667**.

## Forecast check

The earlier retrospective grade counted shifts at the active prime. All three incidence counts were available before the seed was frozen. The independent large-input grade used the known matched control only. The prospective runs read the decimal manifest and source files. For each decimal the program generated the six sections once and reused them across shifts. The seal was recorded before the prediction comparison. [Earlier numerical prediction](cm-horizontal-eight-curve-local-grade.json)

| Small eight-curve policy | Predicted probability | Expected hits in 64 | Observed | Binomial probability of exactly this count | Two-sided exact binomial p-value |
|---|---:|---:|---:|---:|---:|
| Original | 1116416/10171901 | 7.024 | 4 | .08616 | .3151 |
| Doubled | 1141430/10171901 | 7.182 | 6 | .15034 | .8425 |
| Either | 2104496/10171901 | 13.241 | 9 | .05558 | .2188 |

For observed count k and a numerator a in the table, the exact marginal likelihood is binom(64,k) a^k (10171901−a)^(64−k) / 10171901^64. The two-sided p-value sums outcomes with likelihood at most that of k. The binomial comparison models the independent public hash-derived offsets as uniform draws. The three policies reuse those same draws. The either-section prediction is 20.6893%, and the observed fraction is 14.0625%. For the matched 928-bit control the earlier either-section probability was about 2^(−442.4) per shift. The two-shift repeat gives no measurable large-input success rate.

## Replay

Using python-flint, run `python3 cm-horizontal-translation-repeat.py` beside the [modulus-only manifest](torsor-four-slot-inputs.jsonl), [base window solver](cm-horizontal-eight-curve-window.py), [cycle compiler](cm-horizontal-orbit-section.py) and [registered trace helper](cm_horizontal_registered_traces.py). The original run staged only those files, the new program and its frozen protocol. The SHA-256 of the complete address schedule was `13c979cc77c8d37a99352e78a0dc11389ebd202750a448c6f6cb7ccbe1b00140`. The sealed discovery receipt, including runtime, has SHA-256 `e676480b0aa329abc456a5bcbff056077ac6704a35243cbb99aaa2755221cfc8`. Replays can compare the schedule, guards, hits and divisors independently of timing.
