# Exact cutoff-sign transcripts on a balanced semiprime

Alexander Kolpakov — Thanksgiving 2026

All scripts use Python 3.10+ and the standard library. Run from any directory, passing the paths to the scripts and JSON. From this folder the replay commands are

```sh
python3 -B check.py | cmp - results.json
python3 -B batch_check.py | cmp - batch-results.json
python3 -B batch.py example-batch.json
python3 -B batch.py literal-batch.json
```

The last two commands print every maximal inclusive interval of integers carrying one exact sign vector. The two example files are complete public inputs. The compiler never opens the grading file. The test harnesses use the native pair and true slopes in grading-reference.json only as independent reference data for the 239-bit packet. The smaller tests compare the integer relaxation at every position to direct rational allocations, then compare the genuine factors to direct enumeration of the divisors of the entire product. The initially registered protocol.md cites the historical location of the packet. The runnable files use local inputs only.

## Public input

The promise is that n is a product of distinct odd primes p≤q with q/p≤ratio. The default ratio is 2. A multiplier is an explicitly supplied prime factorization under a string key, e.g. "45" mapped to [[3,2],[5,1]]. Factorizations are trusted inputs. Use odd multipliers for the integer-cutoff experiment. The minimum is twice the first factor-pair cutoff, namely the least sum of the two positive operands. A count returns the number of unordered factor pairs with sum at most 2j and requires gcd(n,k)=1. The minimum permits shared primes. A query returns the exact sign, including zero, of the sum of its weighted terms minus threshold. Write exact rational weights and thresholds as integers, fraction strings, or pairs [numerator,denominator]. Each term names its key and kind, either min or count, with an integer j for count. The number of listed divisors is charged.

## Integer compiler

Let P range over the integers from ceil(sqrt(n/ratio)) to floor(sqrt(n)), with P≥2, and replace the other native prime by the rational n/P. For every input multiplier k, native factors on one operand give the constant minimum min(n d+k/d) over d dividing k. Across mixed assignments, multiplying each operand sum by P gives (k/d)P²+nd with d≤sqrt(k), since P≤n/P. For adjacent eligible divisors d,e the two terms cross at P²=nde/k. The pure term after multiplication is linear in P. Comparing quadratics and lines on the integer domain yields the exact lower envelope, including equality points.

For a native orientation putting p in the operand a p, the mixed count inequality is |aP−j|≤isqrt(j²−nk). A negative radicand gives no pairs. For each a dividing k this is one closed integer interval. Its endpoint events plus the pure count give all interval counts. The coprimality and distinct-native-prime hypotheses ensure no double counting at the actual p. A signed sum of these counts and minima, multiplied by positive P, is a rational quadratic on every common piece. The code cuts at its vertex and uses monotone integer comparisons to keep both sides and any exact zeros. Intersect the resulting runs over the written queries. Work is polynomial in the total number of written terms and supplied divisor counts, coefficient bit lengths, and log(n), under ordinary rational arithmetic.

The virtual interval deliberately contains integers that need not divide n or be prime. Its sign transcripts include the true one; the number of virtual transcripts measures this relaxed model. verified_replay sends every distinct transcript through the supplied bounded callback and checks each proposed divisor. The time for those calls is additional. The small decoder control uses a threshold for every integer in its small domain. A growing list of this type has numerical length.

## Uniform bins

For a fixed set of B disjoint bins and a uniform choice among them, a given possible p lies in the selected preimage with probability at most 1/B. This remains true on constant pieces. Half-open edges make the ownership precise; the final bin may also include a finite right endpoint. For a unit-scale range and bins of width on the order of n^(−1/4), the expected *total length* of the candidate-p intervals is O(n^(1/4)). Listing divisors on them via the balanced divisor-window theorem also charges a polynomial cost per interval and input bit lengths. The supplied tests verify exact bin partitions by endpoint arithmetic and allocation checks. They do not implement that lattice algorithm.

## Contents

- batch.py implements nonadaptive sign compilation and verified transcript replay.
- batch_check.py independently checks small allocation models and exact overlaps, and grades the literal packet.
- example-batch.json and literal-batch.json are written CLI inputs. public-input.json contains the underlying factor-free literal packet. grading-reference.json holds its test-only native values.
- check.py, results.json and protocol.md are the earlier public-probe analysis and its unchanged result. batch-protocol.md preregisters the generalized and supplemental controls. batch-results.json records those outputs.

The supplemental seam census found 17 attained integer pure/mixed ties and zero attained integer mixed/mixed seams in its stated range. For coprime k a mixed/mixed seam would require n dividing kP², hence n dividing P because n is squarefree. Such a seam cannot occur on this integer domain. The continuous earlier checker retains rational seams in v=P²/n.
