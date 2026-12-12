# Running the prescribed and exposed Fourier measurements

Use Python 3 with python-flint. The tests were replayed with python-flint 0.9.0. From this directory run the following commands.

```sh
python3 -B check.py | cmp - results.json
python3 -B pivot_check.py | cmp - pivot-results.json
python3 -B check_sampler.py | cmp - sampler-results.json
```

The callable interfaces are in `harmonic_sampler.py`. For example `exposed_direction(143, 127, lambda s: 3*s + 2)` returns the exposed uniform direction s, the chosen b, and one real phase bit, using system randomness by default. The user can pass a seeded Python random generator for a reproducible run. `fixed_direction(143, 7, 2, 1, semiprime=True)` returns a phase bit under the stated semiprime promise. The general fixed-direction interface may return a verified proper factor, which is a separate result of that contract. The exposed-direction interface supports arbitrary binary m. Reference factor data in the checkers grade the resulting laws.
