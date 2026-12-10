# Add reproducible factorization experiments and controls

This research collection tests whether periodic, geometric, spectral and relation-acquisition ideas can help factor semiprimes. It adds organized experiment code, tests, benchmarks and reports, including:

- Five controlled signal studies: prime-gap segments, two clocks, reversible bit echoes, modular random walks and phase coupling.
- Period aggregation, correlations, classical factoring baselines and optional fixed-width CUDA comparisons.
- Small relation-acquisition experiments covering shared fields, one-large-prime pairing, congruence selection and batched smoothness screening.

The signal studies did not show a robust factor-recovery advantage under their stated controls. The relation experiments show some gains on small quadratic-sieve inputs, while local certificates rule out the tested square relations in the selected toy fields. The latter examples use a different selection law and much smaller inputs than the repository's actual source, so they do not estimate its useful-relation rate.

These are finite research experiments, not a production factoring implementation. They do not prove an improvement to the complete factoring bound or an L_N[1/4] algorithm. Some correlation identities determine factors, but their efficient evaluation from public input is still open; GPU timings and toy yields do not establish asymptotic complexity. The [research overview](https://github.com/debuggerone/wimmelbilder/blob/codex/factorization-research-experiments/local-research/README.md) links the hypotheses, results, limitations and reproduction commands.

## Validation

- `var/local-research/venv/bin/python local-research/run.py test`: 103 tests passed, including available CUDA checks; also verified with a fresh environment installed from the pinned requirements.
- Reproduced the balanced-field certificates and the relation, lattice and batched-smoothness benchmarks. Results and environments are generated in ignored `var/` directories.
