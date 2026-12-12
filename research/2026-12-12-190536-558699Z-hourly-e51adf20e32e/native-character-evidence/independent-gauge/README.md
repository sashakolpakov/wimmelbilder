# Optional public-gauge and larger-prime controls

Replay with standard-library Python:

```sh
python3 -B check.py > replay.json
cmp results.json replay.json
```

The registration precedes the implementation and first run. All registered cases passed, and a fresh replay was byte identical. The earlier `/tmp/20261212-hidden-prime-common-t-controls` suite is unchanged.

The ten Jackson fixtures verify the exact Laurent convolution, normalization and vanishing Fourier coefficients needed for Haar reduction modulo the least prime. Independent four-index enumeration covers 3,413 quadruples. The reported RMS is a floating-point diagnostic; its accompanying rational upper bound uses the elementary sine-envelope bound. This is not an exact random generator for the trigonometric noise.

The 465 listed sparse products include 241 with unit-only nonconstant Fourier support, all with uniform reduction at every native prime. The other 224 have biased native projections. In particular frequencies (1,6) modulo 35 fail at both native primes. This is an explicit-list calculation, not a succinct exponential-support product algorithm.

The larger-prime construction is checked on ten distinct-semiprime (n,k) cases and all 8,740 dyadic tickets: 4,644 search for and discover the least prime, 1,572 enter the larger-prime residual, and 4,096 do no search. The 3,072 tickets that discover the factor but still return a fair word are retained. The raw ternary law uses the safe doubled gate constant 2k2^k. All resulting distributions agree exactly with independent Euler-criterion field enumeration. The sampler branch receives n,k and the ticket only; reference factors are grader inputs. Finite trial search and field enumeration replace the asymptotic arithmetic backends.

The six small CRT joint laws are checked against 626 literal uniform-X sites. The recorded output is the raw least-prime sign word together with the full Jacobi word, with fresh independent fair fills wherever either native character is zero. No independence between the two returned words is asserted. The two native field inputs are independent, as supplied by CRT. This part is for distinct-prime semiprimes, not repeated native factors.

Archive only `protocol.md`, `check.py`, `results.json`, this README, `author-evidence-receipt.md`, and `manifest.json`. The replay is disposable. These are optional numerical controls, not an additional manuscript.
