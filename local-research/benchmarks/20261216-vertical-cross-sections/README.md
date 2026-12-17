# Comparing vertical five-kernel sections on known and unknown inputs

The decision threshold for the 28 hard challenges is 12 verified proper divisors. The interleaved decimal manifest includes historical products with known splits and independent generated products matching the bit lengths of the hard inputs. A factor counts only when the integer-input solver returns a number strictly between 1 and the input and exact division succeeds. Known local factors enter the separate graders.

| Experiment | Evidence |
|---|---|
| Paired vertical five-kernel traces at scales 1 and 3 | [Protocol](public-offsets/cm-five-vertical-protocol.md), [results](public-offsets/cm-five-vertical-results.md), [per-input stream](public-offsets/cm-five-vertical-rows.jsonl) |
| Same-center Lucas diagonal and matched ordinary torus | [Protocol](public-offsets/cm-five-dual-protocol.md), [results](public-offsets/cm-five-dual-results.md), [per-input stream](public-offsets/cm-five-dual-rows.jsonl) |
| Width 1024 on each of two independently moved center multipliers | [Protocol](public-offsets/cm-five-million-crossing-protocol.md), [results and controls](public-offsets/cm-five-million-crossing-results.md), [per-input stream](public-offsets/cm-five-million-crossing-rows.jsonl) |
| Planted 986-bit order-23 cross-center example | [Frozen construction](public-offsets/cm-five-cross-resultant-protocol.md), [positive and integer comparator](public-offsets/cm-five-cross-resultant-results.md), [exact local order check](public-offsets/cm-five-cross-resultant-grade.json) |
| Fixed cross-center integer resultants through odd prime exponent 4093 | [Frozen protocol](public-offsets/cm-five-cross-prime-sweep-protocol.md), [per-cohort results and coverage bound](public-offsets/cm-five-cross-prime-sweep-results.md), [per-input stream](public-offsets/cm-five-cross-prime-sweep-rows.jsonl) |

Each large-input campaign returned zero factors on the 28 hard challenges, 28 historical controls and 28 size-matched controls. The initial quartic at scales 1 and 3 split 30/48 and 29/48 ordinary small products respectively. At width 1024, both scales split 9/12 fresh small products, eight in common. The planted 986-bit case split under both the original quartic and the cheaper raw integer comparator.

[Following cycle including cubic rank, paired Shanks fibres and marked-point sections](CYCLE-2035.md)

## Replaying the measurements

The primary quartic solver accepts one decimal integer. From this directory, with Python and python-flint installed, run

```sh
python3 public-offsets/cm-five-vertical-sections.py 49862220861347
```

The 46-bit input gives a cross-center trace equality. For the GMP integer portfolio, compile public-offsets/cm-five-cross-prime-sweep.c against GMP and feed the executable one decimal integer on standard input. The checked-in drivers use clang and the Homebrew GMP prefix on macOS. The isolated drivers deny network and project workspace file reads to the child processes. The constructed-control generator also requires SymPy and PARI/GP.

The JSON and JSONL files preserve each run's original measurements. Drivers that create records exclusively must be replayed in a separate working copy with fresh destinations. Recomputed process CPU times depend on the machine. The frozen input manifests, original row streams, independent grade files and [package digests](SHA256SUMS) make it possible to check decisions without replacing those records. The square-probes directory preserves the earlier torus implementation and its four high-bit controls, imported by the diagonal comparator. Historical grading files retain the supplied labels and exact products. The separate 986-bit diagnostic was constructed by choosing one prime from the public resultant portfolio.
