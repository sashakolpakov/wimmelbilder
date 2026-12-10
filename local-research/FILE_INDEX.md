# Research file index

This is a generated inventory of the organized local research files. For hypotheses, outcomes and limitations, start with the [overview](README.md).

## Source code

| File | Purpose |
| --- | --- |
| [src/compact_period_experiment.py](src/compact_period_experiment.py) | Compact periodic signals and the cost of extracting hidden subperiods. |
| [src/correlation_blocks.py](src/correlation_blocks.py) | Full-cost block evaluation and CRT oracle for periodic correlations. |
| [src/correlation_cuda.cu](src/correlation_cuda.cu) | Exact small-integer consecutive-offset correlations on one CPU or CUDA GPU. |
| [src/correlation_dimensions.py](src/correlation_dimensions.py) | Finite-dimensional correlation identities, with factor-oracle comparison. |
| [src/correlation_estimation_study.py](src/correlation_estimation_study.py) | Finite Monte Carlo precision versus immediate proper-gcd factor discovery. |
| [src/correlation_sampling_search.py](src/correlation_sampling_search.py) | Randomly sample the two-shift gcd signal and keep any factor found. |
| [src/crt_count_dimensions.py](src/crt_count_dimensions.py) | CRT reconstruction of an exact correlation: no free modular-coordinate oracle. |
| [src/distributed_gcd_cuda.cu](src/distributed_gcd_cuda.cu) | CUDA toy benchmark: exact CPU/GPU agreement for one deterministic sample stream. |
| [src/distributed_gcd_sampling.py](src/distributed_gcd_sampling.py) | Reproducible distributed-sampling baseline, not a factoring speedup. |
| [src/elliptic_curve_factor.py](src/elliptic_curve_factor.py) | Bounded toy affine elliptic-curve factor search; no production guarantees. |
| [src/factor_baselines.py](src/factor_baselines.py) | Bounded reproducible randomized baselines for experimental comparison. |
| [src/factor_sum_residue_sieve.py](src/factor_sum_residue_sieve.py) | Small exact CRT sieve for even candidate factor sums, with full accounting. |
| [src/five_hypotheses/__init__.py](src/five_hypotheses/__init__.py) | Exploratory controls for five structural hypotheses. |
| [src/five_hypotheses/bispectrum.py](src/five_hypotheses/bispectrum.py) | Held-out cross-bicoherence versus semiprime factor-ratio labels. |
| [src/five_hypotheses/clock_confirmation.py](src/five_hypotheses/clock_confirmation.py) | Freeze a single band on existing training intervals, then inspect fresh intervals. |
| [src/five_hypotheses/common.py](src/five_hypotheses/common.py) | Deterministic small-integer helpers for exploratory experiments. |
| [src/five_hypotheses/diffusion.py](src/five_hypotheses/diffusion.py) | Random walk on addition/doubling graph; matched square vs semiprime controls. |
| [src/five_hypotheses/echo.py](src/five_hypotheses/echo.py) | Reversible second-order cellular automaton and matched bit-echo controls. |
| [src/five_hypotheses/power_controls.py](src/five_hypotheses/power_controls.py) | Additional odd prime-power controls for affine random-walk diffusion. |
| [src/five_hypotheses/requirements.txt](src/five_hypotheses/requirements.txt) | Pinned dependencies for this experiment package. |
| [src/five_hypotheses/segment_confirmation.py](src/five_hypotheses/segment_confirmation.py) | Freeze a frequency using initial windows and evaluate disjoint larger windows. |
| [src/five_hypotheses/segments.py](src/five_hypotheses/segments.py) | Minor circular-segment spectra, with same-gap permutation controls. |
| [src/five_hypotheses/short_order_audit.py](src/five_hypotheses/short_order_audit.py) | Deterministic short-order factor probe on disjoint test datasets. |
| [src/five_hypotheses/summary.py](src/five_hypotheses/summary.py) | Summarize already saved runs; no selection or statistical recomputation. |
| [src/five_hypotheses/two_clocks.py](src/five_hypotheses/two_clocks.py) | Matched-residue/local-density Morlet comparison in two discrete clocks. |
| [src/hierarchical_factor_experiment.py](src/hierarchical_factor_experiment.py) | Deterministic toy factor search with sequential and block-product variants. |
| [src/lucas_period_factor.py](src/lucas_period_factor.py) | Toy Williams p+1 period aggregation via Lucas V sequences, Q=1. |
| [src/modular_phase_spectrum.py](src/modular_phase_spectrum.py) | Probe quadratic modular phases without gcd in signal generation. |
| [src/montgomery_ecm.py](src/montgomery_ecm.py) | Toy x-only Montgomery-curve ECM with full bounded curve costs. |
| [src/multibase_period_recovery.py](src/multibase_period_recovery.py) | Bounded multi-base search through intermediate powers of one merged period. |
| [src/period_batch_cuda.cu](src/period_batch_cuda.cu) | Fixed-width CPU/GPU experiment: aggregate the same period for many random bases. |
| [src/period_certificates.py](src/period_certificates.py) | Recomputable certificates for a single Pollard p-1 period test. |
| [src/period_collision_recovery.py](src/period_collision_recovery.py) | Examine powers inside a merged period to recover otherwise hidden factors. |
| [src/period_lcm_factor.py](src/period_lcm_factor.py) | Pollard p-1 stage 1: aggregate order periods via lcm(1,...,B). |
| [src/period_outcome_law.py](src/period_outcome_law.py) | Finite CRT audit of all unit bases for the merged-period gcd test. |
| [src/period_stage2.py](src/period_stage2.py) | Elementary bounded second-stage scans for modular and Lucas periods. |
| [src/polynomial_block_factor.py](src/polynomial_block_factor.py) | Toy baby-step/giant-step factorization with schoolbook polynomial arithmetic. |
| [src/prime_index_resonance.py](src/prime_index_resonance.py) | Experimental Fourier analysis on a uniformly spaced prime-index axis. |
| [src/prime_sieve_resonance.py](src/prime_sieve_resonance.py) | Inspect the common period of superposed small-prime divisibility cycles. |
| [src/quadratic_residue_correlation.py](src/quadratic_residue_correlation.py) | Public Jacobi-minus-one quadratic correlation factor identity. |
| [src/ramanujan_spectrum.py](src/ramanujan_spectrum.py) | Exact small semiprime Ramanujan spectrum versus numerical FFT. |
| [src/relation_study/__init__.py](src/relation_study/__init__.py) | Finite diagnostics of relation-source bottlenecks. |
| [src/relation_study/balanced_field.py](src/relation_study/balanced_field.py) | Tiny exact two-block polynomial and one-sided local squareclass witnesses. |
| [src/relation_study/batch_smooth.py](src/relation_study/batch_smooth.py) | Compare independent smoothness stripping with a shared modular product tree. |
| [src/relation_study/batch_smooth_partials.py](src/relation_study/batch_smooth_partials.py) | Equal-output batch screening including verified one-large-prime records. |
| [src/relation_study/large_prime_qs.py](src/relation_study/large_prime_qs.py) | Toy quadratic-sieve relation harvesting with optional one-large-prime pairing. |
| [src/relation_study/lattice_qs.py](src/relation_study/lattice_qs.py) | Finite public congruence-constrained search for smooth quadratic-sieve values. |
| [src/relation_study/verify_report.py](src/relation_study/verify_report.py) | Rebuild each recorded toy field and check its saved local certificates. |
| [src/semiprime_spectrum.py](src/semiprime_spectrum.py) | Finite gcd-signal spectrum: diagnostic experiment, not a factoring method. |
| [src/signed_spatial_fourier.py](src/signed_spatial_fourier.py) | Finite signed spatial sampler; full FFT is an explicit oracle-labelled audit. |

## Tests

| File | Purpose |
| --- | --- |
| [tests/test_balanced_field_study.py](tests/test_balanced_field_study.py) | Correctness checks for balanced field study. |
| [tests/test_batch_smooth.py](tests/test_batch_smooth.py) | Correctness checks for batch smooth. |
| [tests/test_batch_smooth_partials.py](tests/test_batch_smooth_partials.py) | Correctness checks for batch smooth partials. |
| [tests/test_benchmark_bit_scaling.py](tests/test_benchmark_bit_scaling.py) | Correctness checks for bit scaling. |
| [tests/test_benchmark_hard_periods.py](tests/test_benchmark_hard_periods.py) | Correctness checks for hard periods. |
| [tests/test_compact_period_experiment.py](tests/test_compact_period_experiment.py) | Correctness checks for compact period experiment. |
| [tests/test_correlation_blocks.py](tests/test_correlation_blocks.py) | Correctness checks for correlation blocks. |
| [tests/test_correlation_cuda.py](tests/test_correlation_cuda.py) | Correctness checks for correlation cuda. |
| [tests/test_correlation_dimensions.py](tests/test_correlation_dimensions.py) | Correctness checks for correlation dimensions. |
| [tests/test_correlation_estimation_study.py](tests/test_correlation_estimation_study.py) | Correctness checks for correlation estimation study. |
| [tests/test_correlation_sampling_search.py](tests/test_correlation_sampling_search.py) | Correctness checks for correlation sampling search. |
| [tests/test_crt_count_dimensions.py](tests/test_crt_count_dimensions.py) | Correctness checks for crt count dimensions. |
| [tests/test_distributed_gcd_sampling.py](tests/test_distributed_gcd_sampling.py) | Correctness checks for distributed gcd sampling. |
| [tests/test_elliptic_curve_factor.py](tests/test_elliptic_curve_factor.py) | Correctness checks for elliptic curve factor. |
| [tests/test_factor_baselines.py](tests/test_factor_baselines.py) | Correctness checks for factor baselines. |
| [tests/test_factor_sum_residue_sieve.py](tests/test_factor_sum_residue_sieve.py) | Correctness checks for factor sum residue sieve. |
| [tests/test_five_hypotheses.py](tests/test_five_hypotheses.py) | Correctness checks for five hypotheses. |
| [tests/test_hierarchical_factor_experiment.py](tests/test_hierarchical_factor_experiment.py) | Correctness checks for hierarchical factor experiment. |
| [tests/test_large_prime_qs.py](tests/test_large_prime_qs.py) | Correctness checks for large prime qs. |
| [tests/test_lattice_qs.py](tests/test_lattice_qs.py) | Correctness checks for lattice qs. |
| [tests/test_lucas_period_factor.py](tests/test_lucas_period_factor.py) | Correctness checks for lucas period factor. |
| [tests/test_modular_phase_spectrum.py](tests/test_modular_phase_spectrum.py) | Correctness checks for modular phase spectrum. |
| [tests/test_montgomery_ecm.py](tests/test_montgomery_ecm.py) | Correctness checks for montgomery ecm. |
| [tests/test_multibase_period_recovery.py](tests/test_multibase_period_recovery.py) | Correctness checks for multibase period recovery. |
| [tests/test_period_batch_cuda.py](tests/test_period_batch_cuda.py) | Correctness checks for period batch cuda. |
| [tests/test_period_certificates.py](tests/test_period_certificates.py) | Correctness checks for period certificates. |
| [tests/test_period_collision_recovery.py](tests/test_period_collision_recovery.py) | Correctness checks for period collision recovery. |
| [tests/test_period_lcm_factor.py](tests/test_period_lcm_factor.py) | Correctness checks for period lcm factor. |
| [tests/test_period_outcome_law.py](tests/test_period_outcome_law.py) | Correctness checks for period outcome law. |
| [tests/test_period_stage2.py](tests/test_period_stage2.py) | Correctness checks for period stage2. |
| [tests/test_polynomial_block_factor.py](tests/test_polynomial_block_factor.py) | Correctness checks for polynomial block factor. |
| [tests/test_prime_index_resonance.py](tests/test_prime_index_resonance.py) | Correctness checks for prime index resonance. |
| [tests/test_prime_sieve_resonance.py](tests/test_prime_sieve_resonance.py) | Correctness checks for prime sieve resonance. |
| [tests/test_quadratic_residue_correlation.py](tests/test_quadratic_residue_correlation.py) | Correctness checks for quadratic residue correlation. |
| [tests/test_ramanujan_spectrum.py](tests/test_ramanujan_spectrum.py) | Correctness checks for ramanujan spectrum. |
| [tests/test_research_runner.py](tests/test_research_runner.py) | Correctness checks for research runner. |
| [tests/test_semiprime_spectrum.py](tests/test_semiprime_spectrum.py) | Correctness checks for semiprime spectrum. |
| [tests/test_signed_spatial_fourier.py](tests/test_signed_spatial_fourier.py) | Correctness checks for signed spatial fourier. |

## Benchmarks and finite audits

| File | Purpose |
| --- | --- |
| [benchmarks/audit_small_semiprimes.py](benchmarks/audit_small_semiprimes.py) | Exhaustive small-semiprime consistency audit, not a scaling experiment. |
| [benchmarks/benchmark_balanced_field_multiinput.py](benchmarks/benchmark_balanced_field_multiinput.py) | Finite toy witness audit across five explicitly small semiprimes. |
| [benchmarks/benchmark_balanced_field_study.py](benchmarks/benchmark_balanced_field_study.py) | Finite conditioned toy audit; never estimates the production source rate. |
| [benchmarks/benchmark_batch_smooth.py](benchmarks/benchmark_batch_smooth.py) | Account for setup, product tree, rejected values and verified output records. |
| [benchmarks/benchmark_batch_smooth_partials.py](benchmarks/benchmark_batch_smooth_partials.py) | Benchmark equal-output screening with complete one-large-prime records. |
| [benchmarks/benchmark_bit_scaling.py](benchmarks/benchmark_bit_scaling.py) | Deterministic seed tests on varied bit lengths, bounded work and explicit caps. |
| [benchmarks/benchmark_collision_recovery.py](benchmarks/benchmark_collision_recovery.py) | Exhaustive small-N unit-base audit of merged-period collision splitting. |
| [benchmarks/benchmark_factor_sum_sieve.py](benchmarks/benchmark_factor_sum_sieve.py) | Deterministic small, balanced-input CRT-sieve exploration. |
| [benchmarks/benchmark_group_dimensions.py](benchmarks/benchmark_group_dimensions.py) | Small finite comparison of modular, Lucas and elliptic group searches. |
| [benchmarks/benchmark_hard_periods.py](benchmarks/benchmark_hard_periods.py) | Adversarial toy set selected using factor knowledge for evaluation only. |
| [benchmarks/benchmark_hierarchical_factor.py](benchmarks/benchmark_hierarchical_factor.py) | Fixed toy comparison of product blocks and direct odd trial division. |
| [benchmarks/benchmark_large_prime_qs.py](benchmarks/benchmark_large_prime_qs.py) | Equal candidate budget comparison of smooth and one-large-prime relations. |
| [benchmarks/benchmark_lattice_qs.py](benchmarks/benchmark_lattice_qs.py) | Compare a public CRT-constrained sublattice against all points in a fixed span. |
| [benchmarks/benchmark_multibase_period.py](benchmarks/benchmark_multibase_period.py) | Count verified outcomes and complete work of bounded multi-base retries. |
| [benchmarks/benchmark_period_batch.py](benchmarks/benchmark_period_batch.py) | Compare stage-2 gcd batch sizes on the same deterministic inputs. |
| [benchmarks/benchmark_period_batch_cuda.py](benchmarks/benchmark_period_batch_cuda.py) | Repeated full-batch CPU/GPU comparison with exact histogram agreement. |
| [benchmarks/benchmark_period_lcm.py](benchmarks/benchmark_period_lcm.py) | Bounded p-1 tests on fixed exploratory balanced and unbalanced inputs. |
| [benchmarks/benchmark_period_stage2.py](benchmarks/benchmark_period_stage2.py) | Compare stage 1 and elementary stage 2 under fixed public bounds. |
| [benchmarks/benchmark_polynomial_blocks.py](benchmarks/benchmark_polynomial_blocks.py) | Compare toy schoolbook polynomial blocks with direct trial division. |
| [benchmarks/benchmark_randomized_factors.py](benchmarks/benchmark_randomized_factors.py) | Equal input/seed/cap comparison; operation types and caps remain distinct. |
| [benchmarks/benchmark_scaled_statistics.py](benchmarks/benchmark_scaled_statistics.py) | Seeded finite controls at three factor sizes; capped and reproducible. |
| [benchmarks/benchmark_two_period_methods.py](benchmarks/benchmark_two_period_methods.py) | Compare p-1, Lucas p+1 and sequential combination on the same inputs. |
| [benchmarks/benchmark_unbalanced_semiprimes.py](benchmarks/benchmark_unbalanced_semiprimes.py) | Semiprimes with nominally 56 factor bits and different factor-size ratios. |
| [benchmarks/prime_index_comparison.py](benchmarks/prime_index_comparison.py) | Fixed exploratory ordered-prime versus permutation comparison. |
| [benchmarks/prime_weight_spectrum_comparison.py](benchmarks/prime_weight_spectrum_comparison.py) | Fixed exploratory comparison; deterministic signals are counted once per input. |

## Reports

| File | Purpose |
| --- | --- |
| [reports/compact-period-correlation.md](reports/compact-period-correlation.md) | Compact period and exact correlation |
| [reports/distributed-sampling-experiment.md](reports/distributed-sampling-experiment.md) | Distributed sampling baseline for semiprimes |
| [reports/five-structural-hypotheses.md](reports/five-structural-hypotheses.md) | Five structural hypotheses: controlled local experiments |
| [reports/modular-phase-resonance-experiment.md](reports/modular-phase-resonance-experiment.md) | Quadratic modular phase: a gcd-free spectral control |
| [reports/multidimensional-period-research.md](reports/multidimensional-period-research.md) | Period aggregation and dimensional experiments |
| [reports/post-merge-audit.md](reports/post-merge-audit.md) | Post-merge audit of the factorization research experiments |
| [reports/prime-index-resonance.md](reports/prime-index-resonance.md) | Prime-index coordinate experiment |
| [reports/relation-acquisition-and-next-steps.md](reports/relation-acquisition-and-next-steps.md) | Relation acquisition: five current investigations |
| [reports/semiprime-resonance-experiment.md](reports/semiprime-resonance-experiment.md) | Semiprime gcd signal and its spectrum |

## PR drafts

| File | Purpose |
| --- | --- |
| [pr-drafts/research-experiments.md](pr-drafts/research-experiments.md) | Add reproducible factorization experiments and controls |

## Tools

| File | Purpose |
| --- | --- |
| [tools/generate_file_index.py](tools/generate_file_index.py) | Generate a source, test, benchmark and report inventory without importing code. |
