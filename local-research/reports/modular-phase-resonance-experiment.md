# Quadratic modular phase: a gcd-free spectral control

## Question

Can a factor-dependent periodic signal be computed from N without first performing factor-revealing gcd tests? This toy experiment evaluates z(x)=exp(2*pi*i*(x*x mod N)/N) for x=0,...,W-1, and ranks positive-frequency magnitudes of its complex FFT. It compares with a linear modular phase and a seeded random phase. All signal construction uses only public N; p and q construct test cases and label diagnostic frequencies. Candidate periods are checked by public integer divisibility. A success at this verification step includes the cost of all checks and does not establish that the spectrum contains useful factor information.

## Reproduction

Python 3 and NumPy are required. The implementation uses CPU integer arithmetic and floating-point FFT; it is intended for small inputs. W is limited to 2,000,000 and N to signed 64-bit, but floating point cannot resolve every phase for very large N. Timings report only signal and FFT, not validation, sorting, candidate checks or output. The code checks floor(W/k) and ceil(W/k) for each of the top K positive-frequency bins, reporting the number of checks. Factor-labelled ranks are oracle diagnostics only. A linear or random signal can produce a factor simply because this procedure tests many divisors.

```sh
mkdir -p var/local-research/results/benchmarks
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/src/modular_phase_spectrum.py --p 101 --q 113 --lengths 64 256 1024 4096 11413 --top 100 > var/local-research/results/benchmarks/modular-phase-example.json
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/src/modular_phase_spectrum.py --p 103 --q 127 --lengths 256 1024 4096 13081 --top 100 > var/local-research/results/benchmarks/modular-phase-control.json
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m unittest discover -s local-research/tests -p 'test_*spectrum.py'
```

## Observations

For N=101*113 and W=1024, the top-bin candidate checks found 113 in all three modes, including the seeded random control. At W=4096, quadratic and linear modes found 113, and the random control did not. For N=103*127, W=1024 and 4096, both the quadratic and linear modes found 103; the random control did not. These are individual demonstrations, not estimates of success probability. In particular, the checks test floor and ceiling for up to 100 bins, so results can arise from the candidate selection rather than a factor-specific peak. Comparisons use the same W and K, not an equal total-work budget against a competitive factorer.

At W=N, the quadratic magnitudes are mathematically flat for odd N, including odd semiprimes. Indeed, the squared magnitude of the complete quadratic Fourier sum is N: expanding the square and substituting the difference h, the inner geometric sum vanishes unless N divides 2h, and for odd N that occurs only at h=0. Thus there is no factor peak in the full-length magnitude spectrum; tiny differences between bins are floating-point rounding. Sorting those near-ties must not be interpreted as physical or arithmetic peaks. Full N-point sampling is also exponential in input bit length.

This negative control does not rule out other observables, non-magnitude spectral information, or other sampling schemes. To show improvement, a follow-up must predefine candidate selection, evaluate many held-out balanced and unbalanced inputs and random seeds, compare with direct divisibility under equal work, and count all signal generation, FFT, sorting and verification. GPU acceleration changes throughput, not the information content or established exponent.

## Prime-weighted exploratory variant

To adapt the signal to the nonuniform positions of primes, set its amplitude at x to log(x) for prime x and zero for other x; retain the quadratic phase exp(2*pi*i*x²/N). This is one concrete interpretation, not a uniquely implied form of the hypothesis. Generate the prime positions by a sieve independent of p and q. Compare the same quadratic phases with the prime weights randomly permuted, preserving their multiset, and with an unweighted quadratic signal. All modes use the same top 100 bins and floor/ceil divisor checks.

Run `PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/benchmarks/prime_weight_spectrum_comparison.py`. For ten fixed balanced prime pairs and W in {1024,4096}, with five fixed permutations for each pair in the shuffled control:

| W | Prime-weighted | Shuffled weights | Unweighted |
| ---: | ---: | ---: | ---: |
| 1024 | 0/10 | 8/50 | 2/10 |
| 4096 | 2/10 | 4/50 | 8/10 |

A success means at least one of the checked integer candidates divides N. The denominator for the shuffled control includes five runs on each of ten inputs; those 50 trials are not independent test inputs. The deterministic modes are counted once per input. Each trial makes roughly 195–200 divisibility checks, including duplicates. This small, exploratory sample provides no evidence that these weights improve factor recovery; it does not rule out different ways of adapting to prime irregularity. The comparisons are not equal bit-work factoring benchmarks. The sieve, FFT, sorting, checks and potential prime-factor exposure must all be charged in any end-to-end proposal. Larger and held-out input families, fixed parameter choices and equal-cost direct-division controls would be needed before making statistical or scaling claims.
