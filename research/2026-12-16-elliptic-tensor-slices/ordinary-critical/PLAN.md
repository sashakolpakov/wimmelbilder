# Reciprocal-sum benchmark plan

The split benchmark starts with a decimal modulus and ends when exact division verifies a proper divisor. The current qualification target on the 28 hard challenges is 12 splits. Use the 28 size-matched hard controls for the next end-to-end test before advancing a new section to the challenge panel.

## Benchmark → theory → repeat

| Test | Size-matched hard controls, this checkpoint | Corrected challenges |
| --- | --- | --- |
| Original odd products through 31 | 0/28, 4,384 trial divisions | 0/28, 4,040 trial divisions in the earlier run |
| Unit slope, all signed products through 4,096 | 0/28, 5,454,720 trial divisions | Unrun |
| Two slopes from elliptic sections, same product bound | 0/28, 10,953,568 trial divisions | Unrun |
| Five integer lifts at each of 168 prewritten settings | 0/28, 4,196 target progression searches | Unrun |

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
