# Reproducing the weighted scalar experiments

Use a Python environment with NumPy and python-flint. From this directory run:

    python3 -B check.py > first-replay.json
    cmp first-replay.json results.json
    python3 -B outer_check.py > outer-replay.json
    cmp outer-replay.json outer-results.json

The supplied-arm study tests the finite-field congruence, physical deletion signs, two real paired-class prime pads on each large arm, and four CRT reconstructions. The input-only supplement reuses check.py and tests an independently registered fixed rule for selecting the arm from the input length. The two protocols record the seeds, fixed choices, and the known-factor roles. Large stochastic readings use NumPy's binary64 binomial generator in batches, and large rational readings use exact fractions. The source distributions of the prime pads use only public data.
