# Historical factoring benchmark, 17 December 2026

**The completed remote pilot split 0/1 known historical controls (RSA-250) and 0/1 historical challenges (RSA-280).** Starting with the public decimals, the workers tested the linked torsor/twist rectangle and seven tensor sections. A new remote ten-hour experiment began at 01:47:22 UTC. The original local ten-hour experiment is a separate run over 28 challenge-size generated controls. Its 01:47:14 UTC score was 0/28. Every score counts distinct moduli with a verified proper divisor.

## Completed remote CPU pilot

Both moduli were interleaved on an Ubuntu guest with 28 vCPUs. The discovery workers received decimal moduli and deterministic seeds. The two linked-rectangle runs used disjoint seed ranges. Each completed seed included a 128 × 128 linked rectangle and two 128 × 128 single-curve comparisons.

| Input | Bits | First CPU run | Fresh-seed CPU extension | B1 = 255 / 2,047 / 8,191, combined | Linked cells | Each single-curve comparator | Proper divisors |
|---|---:|---:|---:|---|---:|---:|---:|
| RSA-250 | 829 | 1,113 | 1,555 | 897 / 895 / 876 | 43,712,512 | 43,712,512 | 0 |
| RSA-280 | 928 | 1,112 | 1,553 | 897 / 894 / 874 | 43,663,360 | 43,663,360 | 0 |

The first run took 110.86 seconds. The extension took 475.75 seconds. Its workers had lower priority on one CPU after the new section search took over the host. The two stages of the pilot together used under ten minutes of active guest wall time. Each linked-rectangle run had 28 unfinished tasks at its cutoff. The section search overlapped the extension. Summing their wall times would double-count that interval. [First CPU audit](original-cpu-audit.json) · [Extension audit](extension-cpu-audit.json) · [Public decimals](public-inputs.json)

## Seven sections on the same four curves

Each completed batch compared seven sections on four curves, with an equal-sized comparison on matched hash-generated coordinates. The table counts pair evaluations. Coordinates recur across products and across sections.

| Section, comparing its left and right values | Pairs per full batch | RSA-250 pairs | RSA-280 pairs | Verified splits |
|---|---:|---:|---:|---:|
| One curve, x | 36 | 91,944 | 91,908 | 0 |
| One curve, symmetric square | 441 | 1,126,314 | 1,125,873 | 0 |
| One curve, symmetric cube | 3,136 | 8,009,344 | 8,006,208 | 0 |
| Two curves, product | 1,296 | 3,309,984 | 3,308,688 | 0 |
| Three curves, product | 46,656 | 119,159,424 | 119,112,768 | 0 |
| Four curves, product | 1,679,616 | 4,289,739,264 | 4,288,059,648 | 0 |
| Four curves, ∏(1+x) − ∏x | 1,679,616 | 4,289,739,264 | 4,288,059,648 | 0 |

RSA-250 completed 2,554 batches and RSA-280 completed 2,553 in 335.67 seconds. The 5,107 batches represent 17,418,940,279 correlated point comparisons across the seven sections. There were 0 whole-modulus equalities in the curve-coordinate sections. The matched hash-generated coordinates gave zero splits at the same pair counts. The deadline left 28 batches unfinished. [Section counts, timings and audit](varied-sections-audit.json)

The remote and local SHA-256 digests agreed for all three terminal ledgers and manifests. Both linked-rectangle ledgers passed SQLite integrity checks and reproduced every completed counter. Fresh local workers reproduced the arithmetic outputs for each modulus and all three bounds in each ledger. The section ledger passed the same integrity check. Four independent worker reruns reproduced the section counters and coordinate hashes, and 23,416 direct integer gcd checks on sampled entries agreed. These checks verify the implementation on those cases. A deterministic stream of misses, with correlated comparisons and a wall-time cutoff, does not give an unconditional success probability for the next seed. [First CPU audit](original-cpu-audit.json) · [Extension audit](extension-cpu-audit.json) · [Section audit](varied-sections-audit.json)

## Known-control coordinate checks

On RSA-250, a separate frozen test held four curves fixed and took 32 independent right points per curve. All 1,024 cross-pair comparisons and all 64 diagonal comparisons had unit aggregate gcd. After discovery, a separate program checked all 256 field-coordinate readings against the published factors. This gives an end-to-end control for a possible point-normalization error. It also shows that those four genuine fixed-curve batches provided no extra divisor. [Frozen settings](rsa250-fixed-curve-cross-freeze.json) · [Result](rsa250-fixed-curve-cross-result.json) · [Coordinate checks and timing](rsa250-paired-control.md)

A post-run check on RSA-250 regenerated 1,024 curve fingerprints from the decimal and public seeds. A separate grader then opened the published factors. In 128 blocks of eight curves, the original normalized product was excluded at **both** primes in 62 two-curve blocks, 69 four-curve blocks, 63 six-curve blocks and 59 eight-curve blocks. With the native coordinates, all 128 blocks were eligible at both primes at each even arity. All 512 sampled coordinate characters matched the prediction. The eight-curve lower section had zero equalities in 524,288 actual comparisons on the two-depth subset, although 262,206 pairs had compatible quadratic characters at the smaller prime and 263,186 at the larger one. The reported blocks and the two-depth subset were graded retrospectively. No proper divisor was observed. [Post-run grading receipt](historical-tensor-eligibility-grade.json)

## Campaigns in progress at the reporting cutoff

At 01:47:14 UTC the 28 size-matched controls had 913 completed seeds on as many distinct torsors, 14,958,592 linked comparisons and the same number on each single-curve comparator. There were 0 retries and 0 errors. Elapsed time was 51 minutes 41 seconds. Its deadline is 10:55:33 UTC. The per-modulus and per-clock report includes worker CPU and wall times. The frozen logger omits separate counts of whole-modulus setup gcds and single-curve global x equalities.

At 01:47:20 UTC the separate local historical challenge run had 156 completed seeds and zero verified divisors. It shares the 10:55:33 UTC deadline.

At 01:48:33 UTC the remote follow-on had 148 completed tensor batches and 74 completed GMP-ECM curves. Its deadline was 11:47:22 UTC. This checkpoint records its timestamped counts. [Follow-on snapshot](follow-on-snapshot.json)

The guest exposed two A6000 PCI devices and lacked a working CUDA driver. The measured remote timings are CPU timings. The generated local 928-bit control at bound 8,191 took 80.05 seconds on Apple Metal and 260.98 seconds on one CPU worker. All 64 projective points and all 32 complete worker rows matched. [Local Metal receipt](../metal-modular-product/clock-batch-8191-result.json)

The three CPU audit files preserve terminal counts and digests of their original reports, freezes and ledgers. The follow-on snapshot records the hash of the full workspace report. The archive contains aggregate results for the historical runs. Operational configurations, executable remote search programs, credentials, and live databases are outside this checkpoint.

The first-block coordinate check and the shortened, isolated handoff exercise have separate counts. [Production coordinate receipts and rolling handoff](rolling-handoff-status.md)

The subsequent historical campaign has reached its verified stopping condition. [Terminal results](follow-on-terminal-report.md) · [Verified aggregate audit](follow-on-terminal-audit.json)
