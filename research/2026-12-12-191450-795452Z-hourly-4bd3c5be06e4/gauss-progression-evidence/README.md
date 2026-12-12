# One native sign in a hard progression

The ordinary sampler in gauss_sampler.py takes the composite n and the progression start, step and length. It returns one native character value, using a fair sign at zero by default. Pass raw=True for the actual ternary value. The computation checks the unit-step and odd-composite conditions. Examples use sample(n, start, step, length, raw=True). The optional factor callback takes n and supplies a complete list of prime/exponent pairs. The sampler verifies this list. By default it uses FLINT. The theoretical factorization invoice uses Lenstra–Pomerance, and the data do not benchmark that algorithm.

Use Python with python-flint (registered run used Python 3.14.6 and python-flint 0.9.0). From this directory:

    python3 -B check.py
    python3 -B mask_check.py

The first output matches results.json and the second matches mask-results.json. protocol.md and mask-protocol.md give the prespecified cohorts. check.py verifies the ordinary sampler, including a retained-ticket comparison at higher arithmetic precision. The 239-bit sample exercised 32 fair returns with whole factorization disabled. mask_check.py independently expands every modular Fourier term on the finite cases to verify the masked theorem; it does not run a large implicit masked-sampling backend.

The archive may also contain separate reviewers' material outside the author manifest.
