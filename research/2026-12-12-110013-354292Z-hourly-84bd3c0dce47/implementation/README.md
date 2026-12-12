# Running the all-input quadratic tilt

The two sibling modules use the Python standard library. Run from this directory.

~~~sh
python3 haar_tilted_quadratics.py 45 --second-target -- -1 1/2 1
python3 haar_tilted_quadratics.py 45 --untilted -- 1 1
python3 haar_tilted_quadratics.py 45 --estimate -- 1 1 1
python3 -B check_sampler.py
~~~

The first argument is any odd integer at least 3. Pass one rational coefficient in [-1,1] per row. By default the result is a draw from the density proportional to the full product of the row scores. The JSON contains the shared parent U and the per-row polynomial coefficients, hidden first value S, additive error E, and report Z. Use `--second-target` to post the Haar-integrated masked second target as well. The optional `--seed` provides deterministic replay; the default uses system randomness. `--estimate` returns one exact rational, signed, unbiased estimate of the original score normalizer and does not sample a bank.

The bundled `fejer_aligned_sampler.py` is the unchanged Fejér error sampler and trigonometric comparison implementation already published with [the aligned-value manuscript](https://github.com/sashakolpakov/wimmelbilder/blob/88c254a6bbf0bfca548b42b82a824c2102367e44/research/2026-12-12-104324-338563Z-hourly-de7d5006a8e1/implementation/fejer_aligned_sampler.py), SHA-256 `3075e0196a2299dbed8f0989f01f988d02e69c6ed6361e1fde81d71093f520f0`. The all-input program uses only its scalar arithmetic, cyclic noise sampler and uniform unit helper. It does not call the earlier semiprime bank constructor.
