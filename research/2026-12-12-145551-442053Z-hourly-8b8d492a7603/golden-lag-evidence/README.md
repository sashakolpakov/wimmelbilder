# Golden-lag reference sampler

Run these commands from this directory with Python 3.10 or newer. Only the standard library is required.

```sh
python3 -B -c 'from golden import sample; print(sample(143, 12))'
python3 -B check.py | cmp - results.json
```

The function sample(N,t) returns two bits on the same hidden integer. The multiplier is hidden, its lag is fixed by N, and the output uses system randomness by default. For a reproducible draw pass random.Random(seed) as the optional third argument. The output bit equals one when the least residue is below N/2. The admissible inputs are odd N≥3 and 1≤t<N.

The checker uses independent direct enumeration at small moduli and controlled reference gaps for its larger runs. Its frequency computations are finite controls. The manuscript states the separate exposed-multiplier algorithm and the role of fixed-dimensional counting and divisor windows in its cost.
