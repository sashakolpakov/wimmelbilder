# Reciprocal-sum benchmark plan

The split benchmark starts with a decimal modulus and ends when exact division verifies a proper divisor. The current qualification target on the 28 hard challenges is 12 splits. Use the 28 size-matched hard controls for the next end-to-end test before advancing a new section to the challenge panel.

## Benchmark → theory → repeat

| Test | Size-matched hard controls, this checkpoint | Corrected challenges |
| --- | --- | --- |
| Original odd products through 31 | 0/28, 4,384 trial divisions | 0/28, 4,040 trial divisions in the earlier run |
| Unit slope, all signed products through 4,096 | 0/28, 5,454,720 trial divisions | Unrun |
| Two slopes from elliptic sections, same product bound | 0/28, 10,953,568 trial divisions | Unrun |
| Five integer lifts at each of 168 prewritten settings | 0/28, 4,196 target progression searches | Unrun |
| Moving squared sum and difference, both prime assignments | 0/28, 672 certified divisor intervals | Unrun |

Both elliptic slopes existed on every control. After the modulus-only searches were sealed, the known-factor calculation bounded the absolute mean advantage of every harmonic on either slope below \(2^{-458}\) throughout the panel. Changing the harmonic leaves that bound in force. For the next section, specify an arithmetic reason its two cofactor phases should have a short rational ratio. Freeze the section, its work budget and the success criterion before opening the size-matched decimals. Count only proper divisors found by the modulus-only search. [Theory and receipts](../four-mode-displacements/public-offsets/ordinary-critical-hard-control-results.md) · [Aggregate post-seal diagnostics](../four-mode-displacements/public-offsets/ordinary-critical-aggregate-diagnostics.json)

## Reproduce a discovery run

In a scratch copy, change to `four-mode-displacements/public-offsets` inside the benchmark bundle. Use Python with python-flint and put PARI/GP’s `gp` on the executable search path. Run each test with one decimal modulus per input line. The original module also contains a historical population-grading entry point. The replay driver selects only its modulus-only routines. [Replay driver](../four-mode-displacements/public-offsets/ordinary-critical-replay.py) · [Matched control decimals](../four-mode-displacements/public-offsets/ordinary-critical-matched-n.txt)

```sh
for test in original unit elliptic winding
do
    python3 ordinary-critical-replay.py "$test" < ordinary-critical-matched-n.txt > "replay-$test.jsonl"
done
```

Compare arithmetic outcomes by decimal modulus. The original and unit-slope files each contain two rows in a different order from the manifest. Timings depend on the environment. The [earlier challenge rows](../four-mode-displacements/public-offsets/ordinary-critical-previous-challenge-rows.jsonl) retain the original labels, arithmetic results and timing. Each row includes its decimal modulus, joined by label from the [archived challenge input list](../four-mode-displacements/public-offsets/user-rsa-28-decimals.tsv). The [slope freeze](../four-mode-displacements/public-offsets/ordinary-critical-cross-slice-freeze.json) also records a hash of the [earlier vertical-section manifest](../../../local-research/benchmarks/20261216-vertical-cross-sections/public-offsets/cm-five-million-crossing-manifest.json). This checkpoint's discovery manifest contains only the 28 matched control moduli.

The historical challenge extraction uses the `unknown_modulus_only` field of the earlier research receipt, whose SHA-256 is `3f63106dd607d3f1c5b8b4f162a5b1efeb4da670af54bd0cab466396eb112c4f`.

## Moving a squared elliptic section

Start at the elliptic sum or difference \(X_0\). Write the coefficient ratio \((X_0+t)^2/n\bmod D\) and let \(0\le t\le\lfloor n^{1/5}\rfloor\). A centered product of +1 at some harmonic is equivalent to a prime divisor \(r\equiv\pm(X_0+t)\bmod D\) for the assigned slot. A rank-seven integer lattice certifies whole intervals of possible divisors. The two prime assignments on all 28 hard controls gave **0/28**, covering between \(2^{185.49}\) and \(2^{409.41}\) parameter choices per starting section. An independent PARI check reconstructed all 672 short polynomials and found no integer roots. Even the nearest qualifying shift, computed after sealing with the grading factors, lay more than \(2^{274}\) tested lengths away on every control. A new starting section needs an arithmetic reason to place the native residue inside a reachable interval. [Moving section results](../four-mode-displacements/public-offsets/ordinary-critical-moving-square-results.md) · [Independent certificate and post-grade](../four-mode-displacements/public-offsets/ordinary-critical-moving-square-audit.json)

From the same `four-mode-displacements/public-offsets` directory, these commands run both assignments from the decimal input file and verify the archived certificate rows. The upper search's clean mode recomputes both elliptic coordinates per modulus. The public PARI verifier uses the sealed rows and their public input manifest. [Lower search](../four-mode-displacements/public-offsets/ordinary-critical-moving-square-pencil.py) · [Upper search](../four-mode-displacements/public-offsets/ordinary-critical-moving-square-upper.py)

```sh
python3 ordinary-critical-moving-square-pencil.py < ordinary-critical-matched-n.txt > replay-moving-lower.jsonl
python3 ordinary-critical-moving-square-upper.py --clean < ordinary-critical-matched-n.txt > replay-moving-upper.jsonl
python3 ordinary-critical-moving-square-audit.py
python3 ordinary-critical-moving-square-upper-verify.py
```

An isolated archive replay recomputed all 28 inputs from their decimals on each assignment. Every arithmetic field matched, including all 672 certificate windows. Compare the two discovery outputs by modulus, ignoring elapsed time and the upper row's source label. The independently written upper verifier checks the SHA-256 of the original input manifest at its [published archive location](../../../local-research/benchmarks/20261216-vertical-cross-sections/public-offsets/cm-five-million-crossing-manifest.json).

For one million independent, identically distributed section draws per input, let \(p_i\) be the probability that a single section gives a verified split on input \(i\). To expect 12 distinct splits among 28 inputs, the mean of the \(p_i\) must reach at least \(1-(4/7)^{1/10^6}\), approximately \(5.59616\times10^{-7}\). This follows from the concavity of \(1-(1-p_i)^{10^6}\). Use the bound to assess a proposed random search. Qualification requires 12 actual proper divisors verified by exact division on distinct inputs.

## Frozen tensor and torsor sections

The tensor power, external tensor product, dyadic-coordinate tensor, tangent half-flags, paired torsor menus and signed torsor difference each returned 0/28 on the matched controls. Each of the 56 odd-versus-prime comparison products was independently reconstructed. Both signs in the difference section have point order above 32,896 on each native axis on all 28 controls. The earlier corrected-challenge result is 0/28, carried forward with zero new challenge trials. [Results, costs, seeds and replay commands](../four-mode-displacements/public-offsets/matched-section-replay.md)

The two-worker ten-hour experiment uses the original odd indices and three smoothness bounds. Its stopping rule is the wall deadline or the first verified proper divisor. Evaluate the terminal score from that run when it closes. For a distinct menu, compare its native target count and its point-preparation cost on the same generated origins. [Frozen run and receipt hashes](../four-mode-displacements/public-offsets/linked-torsor-ten-hour/freeze.json) · [Timestamped launch snapshot](../four-mode-displacements/public-offsets/linked-torsor-ten-hour/launch-snapshot.json) · [Conditional target count](../four-mode-displacements/public-offsets/linked-torsor-prime-menu-theory.md)

**Choose when to change curves.** The first 84 ten-hour trials used 6.01, 22.10 and 132.51 CPU seconds for 28 distinct torsors at each of the three successive smoothness bounds. Each group of 28 gave 458,752 linked comparisons and zero divisors. At the smallest bound, 255, the post-run Hasse and group-structure calculation bounds the regular hit probability of one fresh admissible slope by \(2^{-59.88}\) throughout the matched panel on the frozen menu. A native point count sharpened the bound on its first curve to \(2^{-445.29}\). For the two larger clocks that panel-wide estimate gives no useful bound. On the first 928-bit modulus we therefore tested the order of the doubled contracted left point using just the decimal. All three clocks gave order above \(2^{24}\) at both hidden primes. This limits the regular hit probability on an additional fresh admissible slope on those curves to 0.006324 on the frozen menu and 0.001954 on the prime-index menu. Each limit includes the finite conic correction. The estimates leave the setup and single-curve comparisons open. The benchmark keeps drawing fresh curves. For a proposed dependent right point, write down its map from the shared parameter and determine the new local equality before budgeting repeated trials. [Three-clock order tests](../four-mode-displacements/public-offsets/linked-torsor-three-clock-order.json) · [Finite law and contraction bounds](../four-mode-displacements/public-offsets/linked-torsor-prime-menu-theory.md) · [First-cycle timing](../four-mode-displacements/public-offsets/linked-torsor-ten-hour/first-cycle-costs.json)

**GPU benchmark.** Time complete modulus-only seeds on the 928-bit hard control, including torsor construction, both scalar multiplications, the linked section, both single-curve comparisons and gcd verification. On Apple M5 the hybrid and CPU paths returned the same 64 exact projective points and all the same worker results across 32 distinct seeds. Their elapsed times were 17.06 and 17.50 seconds in one pair on the shared machine. On the six profiled 928-bit and 2,048-bit endpoint runs, the two long scalar multiplications consumed 96–98% of worker CPU at the largest clock. The authorized next pilot uses two RTX A6000 devices and at most 28 vCPUs for ten minutes. Give the devices disjoint seeds, keep both points of each torsor together, and compare identical rows to a 28-vCPU CPU run. Measure complete seeds per second at each clock. Count distinct verified moduli toward the 12/28 goal. [Interruption checkpoint](../four-mode-displacements/public-offsets/gpu-pilot-recovery.md) · [Batched GPU replay](../four-mode-displacements/public-offsets/metal-modular-product/clock-batch-result.json)

At the 2,047 bound, the complete Apple M5 hybrid processed 32 independently seeded 928-bit tasks in 28.154 seconds, compared with 48.729 seconds for one CPU worker. All 64 projective points and all 32 complete rows agreed. The 1.73× wall-time result comes from one pair of measurements. Separately, on the fixed CM curve the larger prime of the first predeclared control gave an exact 821-fold contraction of the group image between bounds 255 and 2,047. Its single-cell conditional probability remained below \(2^{-450.21}\). The GPU benchmark found zero divisors. [Timing receipt](../four-mode-displacements/public-offsets/metal-modular-product/clock-batch-2047-result.json) · [Fixed-curve calculation](../four-mode-displacements/public-offsets/linked-torsor-prime-menu-theory.md) · [Aggregate grade](../four-mode-displacements/public-offsets/linked-torsor-fixed-cm-cross-clock-grade.json)

The completed paired historical CPU pilot gave 0/1 on the known RSA-250 control and 0/1 on the RSA-280 challenge across both linked runs and the seven-section search. The four-curve RSA-250 coordinate check agreed on all 256 independently graded field readings. [Historical results, wall times and frozen receipts](../four-mode-displacements/public-offsets/historical-dec17/historical-dec17-benchmark-report.md)

## Ten-hour terminal result

At 2026-12-17T10:55:33.959+00:00 the independent audit verified 19,820 completed seeds, 19,820 distinct torsors and 0 split controls among 28 completed controls. The terminal state was `deadline`. Linked comparisons totaled 324,730,880. Completed geometry computations consumed 33,442.680 CPU seconds across 36,000.024 seconds of elapsed time. The corrected-challenge score carries forward at 0/28. [Verified terminal receipt](../four-mode-displacements/public-offsets/linked-torsor-ten-hour/terminal-receipt.json)
