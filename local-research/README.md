# Local factorization research: overview

This folder collects the experiments developed in this conversation. It is separate from the original `wimmelbilder` repository sources. The experiments were developed against commit `a33367d68a72ae601455b01ccdd9b9d6975db3b6`; upstream notes and formalizations remain in their original locations. Everything described here is research, not a released package.

The research goal is an all-input classical expected-time factorization algorithm in L_N[1/4,O(1)], improving on the heuristic NFS scale L_N[1/3,c]. **None of the experiments here establishes that improvement.** Some are exact mathematical identities or checked certificates; others are small benchmarks or negative controls. These categories must not be conflated.

The [post-merge audit](reports/post-merge-audit.md) binds the review to merge `1126f7220dbf766df6f49cfd998a790f73747cba` and separates exact identities and certificates from author-reported numerical results. It records the missing source-law and useful-relation bounds for the target. Numerical summaries below are author-reported; raw result files and test-run logs are not committed. The audit did not rerun experiments or tests.

## Folder map

| Location | Contents |
| --- | --- |
| [src/](src/) | Executable experiment code. `five_hypotheses/` contains the five spectral/geometry tests; `relation_study/` contains the current relation-acquisition studies. Other files contain earlier sampling, period, GPU and factorization baselines. |
| [tests/](tests/) | Automated correctness checks, including independent local witness verification and optional CPU/GPU agreement. |
| [benchmarks/](benchmarks/) | Reproducible finite experiments and audit scripts. These are not production performance claims. |
| [reports/](reports/) | Detailed English research notes, assumptions, results, caveats, references and commands. |
| [pr-drafts/](pr-drafts/) | Combined pull-request description for the research collection. |
| [run.py](run.py) | Entry point that sets source and benchmark import paths and runs commands from the repository root. |
| [FILE_INDEX.md](FILE_INDEX.md) | Generated file-by-file inventory with a short purpose for each source, test, benchmark and report. |
| [tools/](tools/) | Small maintenance utilities, including the file-index generator. |
| [requirements.txt](requirements.txt) | Pinned local Python dependencies. |
| `var/local-research/results/` | Generated JSON, grouped into `benchmarks/`, `five-hypotheses/` and `relations/`; ignored by Git. |
| `var/local-research/bin/` | Optional local CUDA binaries; ignored by Git. |
| `var/local-research/venv/` | Project-local Python environment; ignored by Git. |

## Research tracks and findings

### A. Shared fields and useful relations — current priority

**Question:** Can multiple planted values or acquired units in one structure yield enough useful relations at a paid rate?

**Current repository state:** The upstream checkout already describes compatible factored values in one field and a two-class degree-13 construction. The unresolved point is a useful squareclass-rank drop under the *actual* source law, including original seed incidence and complete costs. [Repository critical path](https://github.com/sashakolpakov/wimmelbilder/blob/a33367d68a72ae601455b01ccdd9b9d6975db3b6/notes/crown-jewel-critical-path.md)

**Author-reported finite check:** [balanced_field.py](src/relation_study/balanced_field.py) constructs a deliberately small, conditioned toy specialization. For one fixed anchor batch and 100 fixed seeds, the authors report 97 fields and three verified direct-factor exits, with two independent local nonsquare witnesses for every produced field. Valid witnesses of that kind exclude a useful binary square relation *for that field*; the individual field records are not committed and were not replayed in the audit. [verify_report.py](src/relation_study/verify_report.py) reconstructs the fields and checks the certificates. The toy anchor law is not the upstream source law and N is below the upstream source guard, so this is not an estimate of its rank-drop probability.

**Details:** [Relation acquisition and next steps](reports/relation-acquisition-and-next-steps.md); tests in [test_balanced_field_study.py](tests/test_balanced_field_study.py); benchmark [benchmark_balanced_field_study.py](benchmarks/benchmark_balanced_field_study.py); generated `var/local-research/results/relations/`.

### B. Large-prime partial relations, lattice selection and shared work

**Hypotheses:** Nearly smooth values may be paired; congruence-restricted points may give more smooth values per tested candidate; shared product trees may reduce repeated smoothness work.

- [large_prime_qs.py](src/relation_study/large_prime_qs.py) pairs partial quadratic-sieve relations with the same large prime and verifies every reconstructed square congruence. In one small input group the median relation count rose from 14 to 67.5 for the same 2000 candidate positions. Unmatched partials and setup are recorded.
- [lattice_qs.py](src/relation_study/lattice_qs.py) restricts candidates to a public CRT sublattice. It checks fewer points and can improve yield per checked point, but misses some smooth values in the same interval.
- [batch_smooth.py](src/relation_study/batch_smooth.py) compares independent stripping with a shared modular product tree. [batch_smooth_partials.py](src/relation_study/batch_smooth_partials.py) extends that comparison to complete one-large-prime records. Outputs are checked for exact equality; on the recorded toys the tree was faster for two larger fixed factor-base bounds, with setup included and candidate generation reported separately.

These are quadratic-sieve toy controls, not implementations of the upstream number-field source. They do not prove a useful ideal relation, preserve a private seed law, or imply a new exponent. The three experiments, their [tests](tests/) and [benchmarks](benchmarks/) are explained in the [relation-acquisition report](reports/relation-acquisition-and-next-steps.md).

### C. Five spectral and geometric hypotheses

**Questions:** Do circle-segment spectra, two clocks and wavelets, reversible bit echoes, modular diffusion, or cross-bicoherence expose useful prime/factor structure?

The [five-hypotheses package](src/five_hypotheses/) implements all five with the controls specified in the [full report](reports/five-structural-hypotheses.md): shuffled gap lists, matched local residue/density nulls, matched bit counts and residues, prime-power controls, and factor-disjoint training/holdout/transfer data. No tested signal showed a reproducible factoring advantage. Important exact observations are that the selected 1/30 circle signal is determined by residue transitions modulo 30, and each sampled modular graph word is an affine map whose factor-producing gcd is covered by a deterministic short-order probe. These do not rule out different signals or graph moves.

See [test_five_hypotheses.py](tests/test_five_hypotheses.py), saved results in `var/local-research/results/five-hypotheses/`, and the [combined PR description](pr-drafts/research-experiments.md).

### D. Periods, correlations and factorization baselines

**Questions:** Can a common period, a compact correlation, repeated bases, a change of algebraic representation, or a GPU reduce the total factorization work?

The [period and dimension report](reports/multidimensional-period-research.md) records exact coprimality-correlation identities; a correlation value can determine the factors, but its fast public computation remains open. Pollard p-1, Lucas, elliptic-curve and polynomial-block experiments provide controls. Failed period trials have scoped certificates; intermediate powers can sometimes split a collision. GPU runs improve throughput for specified fixed-width batches, not the asymptotic number of trials or RSA-sized arithmetic.

Key source files are [period_certificates.py](src/period_certificates.py), [period_collision_recovery.py](src/period_collision_recovery.py), [montgomery_ecm.py](src/montgomery_ecm.py), [polynomial_block_factor.py](src/polynomial_block_factor.py), and the CUDA programs in [src/](src/). Results and tradeoffs are documented in the report, with scripts in [benchmarks/](benchmarks/) and checks in [tests/](tests/). The [combined PR description](pr-drafts/research-experiments.md) covers these experiments.

### E. Earlier baselines and intermediate hypotheses

- [Distributed sampling](reports/distributed-sampling-experiment.md): pooled gcd samples; CPU and CUDA comparisons with fixed-width limits.
- [Semiprime spectra](reports/semiprime-resonance-experiment.md): gcd-signal Fourier peaks and the cost of constructing them.
- [Modular phase and prime weighting](reports/modular-phase-resonance-experiment.md): finite spectral controls and a full-period flat-spectrum identity.
- [Prime-index coordinates](reports/prime-index-resonance.md): equal spacing in prime-index space and the cost of obtaining that coordinate system.
- [Compact-period correlation](reports/compact-period-correlation.md): an exact factor-sum identity and its unpriced fast-evaluation step.

These reports retain the historical experimental results and explicitly describe their limitations. Scripts live in [src/](src/), comparison runs in [benchmarks/](benchmarks/), and checks in [tests/](tests/).

## Reproduce from the repository root

```sh
python3 -m venv var/local-research/venv
var/local-research/venv/bin/python -m pip install -r local-research/requirements.txt
var/local-research/venv/bin/python local-research/run.py test
var/local-research/venv/bin/python local-research/tools/generate_file_index.py
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_balanced_field_study
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_balanced_field_multiinput
var/local-research/venv/bin/python local-research/run.py module relation_study.verify_report
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_large_prime_qs
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_lattice_qs
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_batch_smooth
var/local-research/venv/bin/python local-research/run.py benchmark benchmark_batch_smooth_partials
var/local-research/venv/bin/python local-research/run.py module five_hypotheses.bispectrum
```

All commands charge and report the work they actually execute; benchmarks document when input generation or I/O is outside a timed region. The runner changes to the checkout root so default result paths are stable. Optional CUDA tests run only when the locally compiled binaries and an NVIDIA GPU are available.

The authors report that the organized suite passed **103 tests** in both the project-local environment and a freshly created environment installed from the pinned requirements, including the available CUDA checks. No run logs are committed, and the audit did not rerun the suite. Static inspection confirms 103 declared test functions, which is an inventory rather than a pass result.

For example, compile the fixed-width comparison with:

```sh
mkdir -p var/local-research/bin
/usr/local/cuda/bin/nvcc -O3 -std=c++17 local-research/src/period_batch_cuda.cu -o var/local-research/bin/period_batch_cuda
```

## Status and next question

The complete L_N[1/4] target is open. The most direct next mathematical task is to prove or disprove a useful-relation rate for the repository's *actual* shared-field source, rather than extrapolating from toy fields. Any proposal must give its sampling law and account for setup, all rejected attempts, recursive operands, dependence, seed-fiber preservation, reconstruction and final verification. The local negative certificates and engineering baselines identify testable subproblems; they are not substitutes for that proof.
