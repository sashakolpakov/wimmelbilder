# Historical factoring benchmark, 17 December 2026

**One historical control split from its public decimal.** The separate stock GMP-ECM run recovered ARSE-100 in 6 h 57 min 13.603 s from the recorded launcher timestamp, or 6 h 57 min 36.079 s from the scheduled start. An independent run on the recorded curve reproduced the divisor, and the two 50-digit factors multiply to the frozen input. The ten-hour tensor experiment finished with **0/2 known historical controls and 0/1 historical challenges**. Its concurrent ECM comparison also returned zero splits. Each score counts distinct moduli. [Conventional winner](historical-rsa100-ecm-full/winner.json) · [Independent replay](historical-rsa100-ecm-full/independent-replay.json) · [Ten-hour terminal audit](historical-dec17-remote-long/terminal-audit.json)

## Final historical results

An overnight tensor/torsor split of ARSE-100 is a working hypothesis raised after the first two blocks. Both tensor blocks ended at their deadlines without a split. Their records would look the same whether the remaining wait were an hour or a month, so they do not determine a mean time to first success. The dedicated ECM run supplies one measured time to success. [Ten-hour audit](historical-dec17-remote-long/terminal-audit.json) · [Two-hour follow-on audit](historical-dec17-continuous/block-00001/terminal-audit.json)

| Historical input | Role | Ten-hour tensor batches completed | Concurrent ECM curves completed | Separate conventional run |
|---|---|---:|---:|---|
| ARSE-100 | Known control | 47,949 | 5,431 | Verified split |
| ARSE-250 | Known control | 47,945 | 5,429 | Outside run |
| ARSE-280 | Challenge | 47,945 | 5,430 | Outside run |

On ARSE-100, the tensor run had completed 10,119 batches at the scheduled ECM start (03:30:17 UTC) and 10,176 by the launcher timestamp (03:30:39.476252 UTC). By the end of the winning ECM curve at 10:27:53 UTC, the tensor count had reached 36,615 distinct completed seeds, all clear. From the launcher timestamp through the winning curve’s completion, the tensor run completed 26,439 batches and the dedicated run finished 5,011 clear ECM curves and one winning curve. The methods had different CPU allocations, and a batch and a curve represent different amounts of work. [Tensor trial ledger](historical-dec17-remote-long/trials.sqlite3) · [Scheduled start](historical-rsa100-ecm-full/freeze.json) · [Launcher timestamp](historical-rsa100-ecm-full/launch.json) · [Winning timestamp](historical-rsa100-ecm-full/winner.json) · [Conventional outcomes](historical-rsa100-ecm-full/summary.json)

The three historical inputs accounted for 160,129 completed trials and 18 interrupted trials. A generated comparison input brought the four-input totals to 213,501 completed and 28 interrupted. The frozen historical decimals agree digit for digit with the published inputs. [Terminal report](historical-dec17-remote-long/terminal-report.md) · [Ten-hour inputs](historical-dec17-remote-long/inputs.json) · [Input provenance](challenge-provenance-crosscheck.md)

Whole-worker CPU was recorded for 139,843 of the 143,839 completed historical tensor batches, totaling 78.50 CPU hours. The earlier 3,996 tensor batches have component timings, and the 16,290 concurrent historical ECM curves have worker wall times. A total CPU charge for the historical portion of the ten-hour run cannot be recovered from those fields. The separate conventional ARSE-100 run recorded 110.44 parent-plus-child CPU hours across all 5,027 curve attempts, including 15 interrupted attempts. [Ten-hour timing fields](historical-dec17-remote-long/terminal-audit.json) · [Conventional summary](historical-rsa100-ecm-full/summary.json)

The dedicated ECM schedule was recorded before the hit. Checkpoints at 03:39 and 04:47 UTC contain the same schedule digest. All 5,027 logged attempts match their scheduled input and parameter, including the winner at index 5,011. The final allocation receipt also accounts for the original CPU masks on all 52 recorded surviving threads. [03:39 inventory](historical-dec17-recovery-checks/recollect-20261217T033927-911758Z.json) · [04:47 checkpoint](historical-dec17-recovery-checks/conventional-control-at-three-hours-20261217T044722Z.json) · [Allocation receipt](historical-rsa100-ecm-full/thread-allocation.json) · [Verified closeout](historical-dec17-recovery-checks/recollect-20261217T140643-613585Z.json)

## Historical tensor results after hour ten

The next block reached its two-hour deadline at 13:47:27 UTC with **40,107 additional completed tensor batches on six historical inputs and zero splits**. ARSE-100 accounted for 6,686 batches and ARSE-250 for 6,685. ARSE-280, ARSE-290, ARSE-300 and ARSE-309 each accounted for 6,684. Twelve interrupted historical tensor batches are excluded. Each name was checked against its complete frozen decimal. [Frozen inputs](historical-dec17-continuous/block-00001/freeze.json) · [Terminal audit](historical-dec17-continuous/block-00001/terminal-audit.json) · [Input catalog](challenge-provenance-crosscheck.md)

Across the ten-hour block and its two-hour follow-on, 183,946 historical tensor batches completed. The method split **0/2 known controls and 0/4 challenges**. Among the four challenges, only ARSE-280 appeared in both blocks. [Ten-hour audit](historical-dec17-remote-long/terminal-audit.json) · [Two-hour counts](historical-dec17-continuous/block-00001/verified-summary.json)

Those 183,946 historical tensor rows contain **163,891 distinct combinations of modulus, method label and recorded seed**. Of these, 20,055 appear once in each block. Across all inputs and methods, 356,110 completed rows contain 326,535 distinct combinations, with 29,575 appearing in both blocks. Each block also has 28 interrupted rows, excluded throughout. The comparison uses the full frozen decimal for each input. A recurring combination can have different settings in the two blocks. Neither row counts nor distinct combinations establish statistical independence. [Ten-hour ledger](historical-dec17-remote-long/trials.sqlite3) · [Two-hour ledger](historical-dec17-continuous/block-00001/trials.sqlite3)

## Direct checks on generated inputs

On the 79-bit input 556963889541703741910191, the linked torsor comparison returned 969679230901. Exact division gave the cofactor 574379518291. An isolated replay starting with the decimal reproduced the divisor. [Linked comparison replay](torsor-linked-twist-repeat-40-replay.json)

On the 32-bit input 2627069369, the four-curve section returned 61609, with cofactor 42641. An independent check at the recorded coordinates found that only the full four-curve combination vanished modulo 61609. Every nonempty subset was nonzero modulo 42641. The isolated replay reproduced the discovery. These generated examples establish that both methods can return a proper divisor. The historical score counts only the named historical inputs above. [Four-curve replay](four-curve-one-sided-pilot.replay.json) · [Subset check](four-curve-one-sided-check.json)

## Completed remote pilot

Both moduli were interleaved on an Ubuntu guest with 28 vCPUs. The discovery workers received decimal moduli and deterministic seeds. The two linked-rectangle runs used disjoint seed ranges. Each completed seed included a 128 × 128 linked rectangle and two 128 × 128 single-curve comparisons.

| Input | Bits | First CPU run | Fresh-seed CPU extension | B1 = 255 / 2,047 / 8,191, combined | Linked cells | Each single-curve comparator | Proper divisors |
|---|---:|---:|---:|---|---:|---:|---:|
| ARSE-250 | 829 | 1,113 | 1,555 | 897 / 895 / 876 | 43,712,512 | 43,712,512 | 0 |
| ARSE-280 | 928 | 1,112 | 1,553 | 897 / 894 / 874 | 43,663,360 | 43,663,360 | 0 |

The first run took 110.86 seconds. The extension took 475.75 seconds. Its workers had lower priority on one CPU after the new section search took over the host. The two stages of the pilot together used under ten minutes of active guest wall time. Each linked-rectangle run had 28 unfinished tasks at its cutoff. The section search overlapped the extension. Summing their wall times would double-count that interval. [First CPU audit](historical-dec17-remote-cpu/audit.json) · [Extension audit](historical-dec17-remote-extension/audit.json) · [Public decimal inputs](historical-dec17-public-inputs.json)

## Seven tensor sections on the same four curves

Each batch generated four torsors from the public modulus and contracted their points and twists with an even scalar. On each curve, the six slots were the abscissas at odd multiples 1 through 11. The twist abscissas were divided by the twist parameter. For a tensor power of one curve, each side used all unordered index choices with repetition. For a product of distinct curves, it used every choice of one index per curve. The seventh section evaluated the lower-degree polynomial on the same four axes. A polynomial product evaluated over the opposite list checks all pairwise differences for a nonunit. Any affected row is expanded to recover an individual proper divisor.

| Section, comparing its left and right values | Pairs per full batch | ARSE-250 pairs | ARSE-280 pairs | Verified splits |
|---|---:|---:|---:|---:|
| One curve, x | 36 | 91,944 | 91,908 | 0 |
| One curve, symmetric square | 441 | 1,126,314 | 1,125,873 | 0 |
| One curve, symmetric cube | 3,136 | 8,009,344 | 8,006,208 | 0 |
| Two curves, product | 1,296 | 3,309,984 | 3,308,688 | 0 |
| Three curves, product | 46,656 | 119,159,424 | 119,112,768 | 0 |
| Four curves, product | 1,679,616 | 4,289,739,264 | 4,288,059,648 | 0 |
| Four curves, ∏(1+x) − ∏x | 1,679,616 | 4,289,739,264 | 4,288,059,648 | 0 |

ARSE-250 completed 2,554 batches and ARSE-280 completed 2,553 in 335.67 seconds. The 5,107 batches represent 17,418,940,279 correlated point comparisons across the seven sections. There were 0 whole-modulus equalities in the curve-coordinate sections. The matched hash-generated coordinates gave zero splits at the same pair counts. The deadline left 28 batches unfinished. [Section freeze](historical-dec17-remote-tensor/freeze.json) · [Terminal audit](historical-dec17-remote-tensor/audit.json) · [Section source](historical-tensor-sections-dec17.py)

The remote and local SHA-256 digests agreed for all three terminal ledgers and manifests. Both linked-rectangle ledgers passed SQLite integrity checks and reproduced every completed counter. Fresh local workers reproduced the arithmetic outputs for each modulus and all three bounds in each ledger. The section ledger passed the same integrity check. Four independent worker reruns reproduced the section counters and coordinate hashes, and 23,416 direct integer gcd checks on sampled entries agreed. These checks verify the implementation on those cases. A deterministic stream of misses, with correlated comparisons and a wall-time cutoff, does not give an unconditional success probability for the next seed. [Tensor grade](historical-tensor-sections-grade.py) · [Linked-rectangle grade](historical-dec17-grade.py)

## What the comparisons change

On ARSE-250, a separate frozen test held four curves fixed and took 32 independent right points per curve. All 1,024 cross-pair comparisons and all 64 diagonal comparisons had unit aggregate gcd. After discovery, a separate program checked all 256 field-coordinate readings against the published factors. This gives an end-to-end control for a possible point-normalization error. It also shows that those four genuine fixed-curve batches provided no extra divisor. [Frozen settings](rsa250-fixed-curve-cross-freeze.json) · [Graded result](rsa250-fixed-curve-cross-result.json)

For an even scalar on the curve used here, a regular doubled abscissa is a square at each prime. Dividing a twist abscissa by its scale can change its quadratic character. An even number of normalized axes can consequently exclude equality at both primes for an entire seed. Restoring each scale makes both primes eligible for a product comparison. The new experiment evaluates both coordinate conventions on the same points and records what changes. Eligibility alone gives no collision. [Eligibility argument](historical-tensor-eligibility.md)

A post-run check on ARSE-250 regenerated 1,024 curve fingerprints from the decimal and public seeds. A separate grader then opened the published factors. In 128 blocks of eight curves, the original normalized product was excluded at **both** primes in 62 two-curve blocks, 69 four-curve blocks, 63 six-curve blocks and 59 eight-curve blocks. With the native coordinates, all 128 blocks were eligible at both primes at each even arity. All 512 sampled coordinate characters matched the prediction. The eight-curve lower section had zero equalities in 524,288 actual comparisons on the two-depth subset, although 262,206 pairs had compatible quadratic characters at the smaller prime and 263,186 at the larger one. This measures why a normalization deserves changing and how much remains after that change. [Post-run grading receipt](historical-tensor-eligibility-grade.json)

## Local benchmark checkpoints and final results

The local ARSE-280 run closed at its deadline with 12,466 completed tasks and zero splits. The separate generated-control run closed with 19,820 completed tasks and zero splits over 28 inputs. [Historical challenge receipt](historical-rsa280-dec17/reports/terminal-20261217T105533Z.json) · [Generated-control receipt](linked-torsor-ten-hour/reports/terminal-20261217T105533Z.json)

At 01:47:14 UTC the 28 size-matched controls had 913 completed seeds on as many distinct torsors, 14,958,592 linked comparisons and the same number on each single-curve comparator. There were 0 retries and 0 errors. Elapsed time was 51 minutes 41 seconds. Its deadline is 10:55:33 UTC. The per-modulus and per-clock report includes worker CPU and wall times. The frozen logger omits separate counts of whole-modulus setup gcds and single-curve global x equalities. [Complete 28-input interim report](linked-torsor-ten-hour/reports/interim-20261217T014714Z.md) · [Latest status](linked-torsor-ten-hour/status.json)

The independent local ARSE-280 run started at 01:34:59 UTC on seeds beginning at 1,000,000. At 01:47:20 UTC it had 156 completed seeds and zero verified divisors. It shares the 10:55:33 UTC deadline. Its seeds are disjoint from both remote pilot ranges. [Local ARSE-280 report](historical-rsa280-dec17/reports/interim-20261217T014720Z.md)

## Remote ten-hour protocol and opening checkpoint

The run began at 01:47:22 UTC. The deadline is 11:47:22 UTC, or an earlier independently replayed proper divisor. All 28 vCPUs are assigned. Twenty-two workers compare tensor sections. Six run stock GMP-ECM 7.0.5 with deterministic curves and stage-one bounds of 250,000, 1,000,000 and 3,000,000, with specified stage-two bounds. The historical known controls are ARSE-100 and ARSE-250. ARSE-280 is the historical challenge, and matched-hard-0 is the 928-bit size-matched control. A GMP-ECM discovery has its own label. [Frozen sources, moduli and CPU allocation](historical-dec17-remote-long/freeze.json)

Each tensor batch uses eight curves. It compares the first, second and third symmetric powers on one, and the products of 1, 2, 3, 4, 6 and 8 distinct curves at odd-part bounds of 255, 2,047 and 8,191. Slot widths are 6, 6, 6, 6, 3 and 2, respectively. The lower section is also evaluated for each arity from two up. The ledger records distinct affine-value comparisons, whole-modulus coincidences, witnesses and timings by section. The independent pools rotate across the four inputs. Every candidate stops the run for an isolated re-evaluation and exact division. A read-only local observer mirrors the heartbeat and receives the terminal audit. [Latest remote heartbeat](historical-dec17-remote-long/status.json) · [Remote supervisor](historical-tensor-ten-hour.py) · [Terminal auditor](historical-tensor-ten-hour-report.py)

At 01:48:33 UTC, the follow-on had 148 clear tensor batches and 74 clear GMP-ECM curves. It had 22 tensor workers and six ECM workers active. [Timestamped receipt](historical-dec17-remote-long/checkpoint-20261217T014833Z.json)

Both A6000 PCI devices are present in the guest. Neither had a bound kernel driver, a CUDA device node or a loadable CUDA driver library. No driver installation or reboot was performed. The remote results are CPU timings. On the local Apple GPU the 8,191-bound control took 80.05 seconds against 260.98 seconds on one CPU worker, with 64 exact matching points. [Guest hardware check](metal-modular-product/a6000-historical-preflight.json) · [Local Metal receipt](metal-modular-product/clock-batch-8191-result.json)

## Arithmetic validation and the 02:27 UTC checkpoint

At 02:27:24 UTC on 17 December the remote supervisor reported 22 active tensor workers and six active GMP-ECM workers. Its recorded error was null. The completed-row counts below are interim counts from that single original block.

| Input | Tensor batches cleared | ECM curves cleared | Proper divisors |
|---|---:|---:|---:|
| ARSE-100 | 1,221 | 613 | 0 |
| ARSE-250 | 1,221 | 612 | 0 |
| ARSE-280 | 1,221 | 612 | 0 |
| matched-hard-0 | 1,220 | 611 | 0 |

The faster CPU arithmetic reproduced all six original historical rows at the three clocks on ARSE-250 and ARSE-280. Three additional reference replays gave 180 exact section-record comparisons. Complete ARSE-250 CPU times fell from 1.294 to 1.092 seconds, 4.350 to 1.736 seconds, and 28.273 to 3.784 seconds at bounds 255, 2047 and 8191. These measurements include the GMP subprocess, the section computation and final cache cleanup. All six discovery rows cleared. [Full-worker replay](cpu-gmp-clock/full-row-replay/grade.json)

Arithmetic fixtures also exercised positive section witnesses and nonunit coordinate guards. A subsequent supervisor regression exposed a tuple/list mismatch in the original live-hit verification, even when the separately computed integer outcomes agreed. The accelerated continuation normalizes those pairs at its return boundary. Its checkpoint and accepted-divisor regression passed. At 02:31 UTC the existing schedule continued with the faster recurrence. The transition retained every one of 7,996 completed records and all 8,024 input/seed assignments, with the original deadline. Of 28 running trials, 27 retried once and one completed under its original attempt. The independent local check verified 1,568 completed GMP rows at 02:34 UTC. [Positive operand checks](cpu-gmp-clock/full-row-replay/positive-grade.json) · [Continuation implementation](historical-tensor-fast-resume.py)

A separate 25.07-second measurement attributed 27.82 CPU-seconds per elapsed second to the active benchmark tree on 28 allowed processors. [Utilization receipt](historical-dec17-remote-long/occupancy-25s.json)

The next-block dispatcher has the GMP release installed. Its isolated handoff produced 16 tensor rows, six ECM rows and 219 CM rows, matched both section profiles, and added no work when reopening the expired test deadline. These are implementation checks. [Handoff receipt](historical-continuous-handoff-gmp.json) · [Deployment receipt](historical-continuous-gmp-deployment.json)

## First continued batches

The first 64 completed GMP rows for each input and clock give 768 new full-batch measurements. Every one cleared. The table reports median complete worker CPU seconds, including subprocess CPU. Each selected row has its seed and compressed-payload commitment in the receipt.

| Input | Bound 255 | Bound 2,047 | Bound 8,191 |
|---|---:|---:|---:|
| ARSE-100 | 0.522 | 0.763 | 1.650 |
| ARSE-250 | 1.083 | 1.699 | 3.824 |
| ARSE-280 | 1.237 | 2.009 | 4.683 |
| matched-hard-0 | 1.233 | 1.996 | 4.653 |

[Continued-run timing receipt](historical-dec17-remote-long/first-fast-timing.json) · [Independent transition audit](historical-dec17-recovery-checks/independent-transition-20261217T023315Z.json)

The grouped section comparison has passed its complete paired check. On six fixed ARSE-250 profile/clock cases, eighteen full rows per implementation used 32.602625 CPU seconds with separate comparisons and 30.943431 seconds with grouped comparisons, including GMP subprocess time. That is a 5.09% reduction for this replay. All 117 ordered case-columns, numerical operands, guard order and first-witness outputs agreed. The separate Linux packaging check reproduced 39 section outputs. These checks found no historical divisor.

At 02:47:54 UTC the validated snapshot was installed for subsequent blocks. The active first experiment retained supervisor 21146, its frozen inputs and schedule, 22 tensor workers, six ECM workers and the deadline of 11:47:22.786060 UTC. A content-addressed snapshot retains both source and validation bytes. Shared comparison time is recorded once per group. [Six paired cases](historical-cycle-registered-sections-audit.json) · [Linux check](historical-registered-guest-check.json) · [Installation](historical-continuous-registered-deployment.json) · [Independent scope review](historical-dec17-recovery-checks/registered-deployment-and-stopped-followup.md)
