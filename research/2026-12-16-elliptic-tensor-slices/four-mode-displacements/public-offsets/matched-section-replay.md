# Tensor and linked-torsor tests on 28 generated controls

The 28 size-matched controls have 928 to 2,048 bits. Every completed modulus-only search below scored **0/28** by exact division. The earlier corrected-challenge score of **0/28** carries forward from the original odd-product benchmark. The searches in this checkpoint ran on the generated controls. [Frozen decimal panel](ordinary-critical-cross-slice-freeze.json) · [Aggregate results and receipt hashes](matched-section-checkpoint.json)

| Arithmetic condition tested | Work completed |
| --- | ---: |
| Tensor power of one elliptic curve, five arities through 24 | 235,802,392 folded sign assignments |
| Tensor product of distinct curves, same arities | 235,802,392 folded sign assignments |
| Six curves, dyadic multiples of the final mark | 496 certified integer polynomials, zero integer roots |
| Two translated tangent half-flags | 939,065,400 mixed frequencies |
| Original odd linked-torsor menu and the prime replacement | 458,752 live cells on each menu |
| Signed difference of a torsor point and its transported twist point | 458,752 quadratic resultants |

## The native half-bit and the written predictor

At a total $R$ let $i=R/q\bmod p$, $j=R/p\bmod q$, $e=2R\bmod n$. The XOR of the two native half flags, adjusted by the public half flag of $R$, is the carry $C$ in the sum of the two doubled CRT coordinates. Thus $C+e/n-1$ is a sum of two native sawtooth functions. Its centered Fourier support lies on nonzero proper multiples of $p$ or $q$. On a separate factor-generated small control, 3,735,552 linked half-XOR responses per arm recovered the divisors. Independent donor responses at the same budget returned only unit gcds. This is a conditional readout test. [Frozen query protocol](paired-half-xor-protocol.md) · [Small-control receiver and donor comparison](paired-half-xor-check.py)

For a written real predictor consisting of one sine and a product of cosines, the candidate frequencies are the signed sums of the written slopes. A unit gcd for every nonzero sum proves zero centered covariance. For the two marked tangent half-flags the blind predictions matched 28,829 of 57,344 factor-graded labels. The public lower-half prediction matched 42,822. The post-seal uniform bound on absolute covariance was below $2^{-227}$ on all 28 controls. [Tensor implementation](paired-carry-elliptic-tensor.py) · [Two-tangent implementation](two-curve-tangent-carry.py) · [Frozen tangent predictions and tally](two-curve-tangent-carry-seal.json)

The dyadic section writes its last $b$ slopes as powers of two times the abscissa $V$. Their signed sums are the odd multiples in one interval. A lattice of integer polynomials certifies the divisor search for each of 16 other sign assignments at once. The largest represented populations ranged from $2^{189}$ through $2^{413}$ per input. All 448 maximum-width certificates and 48 timing certificates passed independent integer-root checks. The panel took 17.97 wall seconds. On the separately timed 928-bit moving-square instance, ranks 7, 12 and 16 covered widths of 197.77, 210.05 and 215.71 bits at median costs of 0.0107, 0.0731 and 0.3066 CPU seconds per interval. Rank 24 gave 221.13 bits in one 14.46-CPU-second observation. [Dyadic solver](paired-carry-dyadic-block.py) · [Certificate audit](paired-carry-dyadic-block-audit.json)

## Costs on the shared host

The two high-arity tensor families together used 53.40 CPU seconds and 240.23 summed per-input wall seconds. A separate one-versus-four-worker replay on indices 0, 9, 18 and 27 predicted 2.64× speedup from the prior input costs. It measured 22.245 versus 9.398 wall seconds, a 2.37× speedup. Total CPU use including the driver was 0.002145 and 0.002225 core-hours. Sampled combined worker RSS peaked at 149.64 and 291.98 MiB. The four-worker configuration's largest individual child peaked at 95.80 MiB. One timing per configuration was taken on a heavily loaded 10-core Apple M5, with one FLINT thread per worker. [Throughput driver](paired-carry-worker-throughput.py)

On the same 28 fresh torsor origins, right-table preparation used 0.504 CPU seconds for the odd menu and 0.652 for the prime menu. Scans used 0.387 and 0.373. Including shared costs in each standalone estimate gave 3.076 and 3.209 CPU seconds, or 10.204 and 11.120 wall seconds. The paired run shared the origin, both contractions and the left table, consuming 4.190 CPU seconds and 14.198 wall seconds. All 56 product gcds were one, with zero chart guards. Independent affine addition reproduced every product from 917,504 literal cells. The signed rational menus contain 26,462 and 32,768 values before local group identifications. Their realized divisor count was equal. [Frozen menus and seeds](linked-torsor-prime-menu-pilot-freeze.json) · [Conditional incidence formula](linked-torsor-prime-menu-theory.md) · [Affine replay](linked-torsor-prime-menu-check.json)

The signed-difference repeat used 6.853 CPU seconds and 30.286 summed wall seconds on another frozen set of common operands. Both signed difference points have order above 32,896 at *both* primes on all 28 inputs, using the quadratic extension where needed. The independent check reproduced both full products on the 928- and 2,048-bit endpoints. [Derivation and costs](linked-torsor-signed-difference-results.md) · [Endpoint replay](linked-torsor-signed-difference-audit.json)

## Reproduce the arithmetic

Use a writable scratch copy of this directory. The original environment used Python 3.14.6 and python-flint 0.9.0 with FLINT 3.6.0. The dyadic certificate auditor calls PARI/GP on the executable path. The throughput driver also needs psutil and macOS for its RSS accounting. The commands below supply just the matched decimal list to the discovery programs. The archive hash verifier compares all arithmetic fields across all rows after dropping timing fields.

```sh
python3 -B paired-carry-elliptic-tensor.py < ordinary-critical-matched-n.txt > paired-carry-elliptic-tensor-matched-hard.jsonl
python3 -B paired-carry-dyadic-block.py --profile-first < ordinary-critical-matched-n.txt > paired-carry-dyadic-block-matched-hard.jsonl
python3 -B linked-torsor-signed-difference.py < ordinary-critical-matched-n.txt > linked-torsor-signed-difference-matched-hard.jsonl
python3 -B matched-section-replay-hash.py paired-carry-elliptic-tensor-matched-hard.jsonl paired-carry-dyadic-block-matched-hard.jsonl linked-torsor-signed-difference-matched-hard.jsonl
python3 -B paired-carry-elliptic-tensor-endpoint-audit.py
python3 -B paired-carry-dyadic-block-audit.py
python3 -B linked-torsor-signed-difference-audit.py
python3 -B two-curve-tangent-carry.py < ordinary-critical-matched-n.txt > replay-tangent.jsonl
python3 -B linked-torsor-prime-menu-pilot.py run
python3 -B linked-torsor-prime-menu-check.py
python3 -B linked-torsor-prime-menu-public-order.py
```

The prime-menu pilot uses exclusive result creation. Its audit regenerates the same locations by affine arithmetic. The tensor throughput driver uses the prior full tensor JSONL at the standard filename above. After regeneration, its prediction uses the new local serial CPU measurements. The original byte-level digests, including original timing fields, are in the aggregate receipt.

## Ten-hour run at launch

At **01:04:36.569 UTC on 17 December 2026** the run had completed 156 distinct seeds across all 28 controls, with 0 verified splits. It had executed 2,555,904 linked cells and the same number in each of the two single-lane searches, using 256.521 worker CPU seconds. The run started at 00:55:33.133 UTC with two workers and a deadline of 10:55:33.133 UTC. These numbers describe the timestamped snapshot. [Launch-period counts](linked-torsor-ten-hour/launch-snapshot.json) · [Immutable seed schedule and source hashes](linked-torsor-ten-hour/freeze.json)

For a bounded single-task replay from this directory, run the command below. The task index selects the disclosed seed and clock. The full run can also be started from a fresh scratch copy with `python3 -IB linked-torsor-ten-hour/src/linked-torsor-ten-hour.py run`. It creates its own local ledger.

```sh
python3 -IB linked-torsor-ten-hour/src/linked-torsor-ten-hour.py worker "$(head -1 ordinary-critical-matched-n.txt)" 0
```

## Fixed 928-bit GPU benchmark

The two initial scalar multiplications used 91.70% of aggregate worker CPU time across six endpoint tasks. Replaying the tasks from their public moduli verifies the full arithmetic rows against the published hashes. On 32 new seeds the one-worker CPU and Apple M5 hybrid runs agreed on all 64 projective points and all three comparison tables per seed. Their wall times were 17.50 and 17.06 seconds. [Six-task profile](linked-torsor-clock-profile.json) · [Profile replay](linked-torsor-clock-profile.py) · [Pairwise batch receipt](metal-modular-product/clock-batch-result.json)

CUDA source emulation reproduced the exact frozen Metal state, a fresh CPU worker row, and three fresh worker rows split unevenly across two logical devices. Hardware timings in these receipts come from the Apple M5. [Backend validation](metal-modular-product/CUDA.md) · [Recovery checkpoint](gpu-pilot-recovery.md)

The separate two-row rectangle calculation used supplied unsigned bin gaps. The public small-pair replay checked all 29,516 fixtures. Known factors supplied the gaps for the three graded examples. [Rectangle coverage and four possible lifts](folded-bin-gap-rectangles.md)
