# Semiprime gcd signal and its spectrum

## Research question

Can factor-dependent periodicities in an observable derived only from N be detected from fewer observations than a direct gcd search? This experiment measures the spectrum of one simple observable. It is a diagnostic baseline, not a claim of an improved factoring algorithm or a connection between physical resonances and numbers.

For distinct primes N=pq define s(x)=1 when 1<gcd(x,N)<N, and 0 otherwise. Its hits are multiples of p or q, except multiples of N. The full sequence has period N. On one full period its discrete Fourier transform has components at bins divisible by p or q; the fundamentals corresponding to periods p and q occur at bins q and p respectively. The signal already reveals a factor at every nonzero sample: compute gcd(x,N). Therefore detecting its peaks cannot by itself beat obtaining the same gcd during signal construction.

## Procedure

The input p and q define small controlled test cases and provide oracle labels for analysis only. The observable and candidate verification use only N. Compute samples x=1,...,W, then the absolute real FFT after excluding the constant component. Rank bins by amplitude (ties use lower bins first). For the top K, check floor(W/k) and ceil(W/k) against N using public divisibility. Separately report the rank near frequency 1/p and 1/q; these oracle-labelled ranks are diagnostics, not information available to a factoring algorithm. Finite windows produce spectral leakage, unresolved peaks and harmonics, and the ranking can return a factor for reasons other than correctly resolving a fundamental.

The implementation requires Python 3 and NumPy, uses signed 64-bit integers, and caps W at five million. It runs on CPU; NumPy's FFT here is not a GPU implementation. CPU and optional GPU experiments should be compared only with the same signal, data sizes and initialization costs. Timings separately report signal and FFT computation; they do not include sorting, validation, candidate checks or output, so they are not an end-to-end factoring benchmark.

```sh
mkdir -p var/local-research/results/benchmarks
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/src/semiprime_spectrum.py --p 101 --q 113 --lengths 64 256 1024 4096 11413 --top 100 > var/local-research/results/benchmarks/spectrum-example.json
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m unittest discover -s local-research/tests -p 'test_semiprime_spectrum.py'
```

## Example and interpretation

For N=11413=101*113 with top 100 bins, the observed counts are:

| Samples W | Nontrivial gcd hits | Verified factors from top 100 bins |
| ---: | ---: | --- |
| 64 | 0 | none |
| 256 | 4 | none |
| 1024 | 19 | 113 |
| 4096 | 76 | 113 |
| 11413 | 212 | 101, 113 |

When W=64 there are no hits because the first possible hit is x=101; the all-zero spectrum is reported with no peaks. At W=256 the signal already includes the factors at x=101 and x=113, even though the top-bin period estimates do not recover them. This is a fixed, contiguous sampling schedule; it says nothing about random windows or other signals. Multiple peaks are harmonics and the finite-bin ordering depends on W and the threshold K. A full N-point transform is especially expensive: N grows exponentially in input bit length, and the FFT itself uses O(N log N) operations and O(N) space.

## Next hypothesis

Seek an observable computable from N that provides a factor-dependent signal without first performing factor-revealing gcd tests. Specify its sampling cost, expected signal-to-noise ratio and recovery method, then compare end-to-end cost and probability of success with direct gcd sampling across balanced and unbalanced semiprimes. Account for all sampling, FFT, peak searches, precision and verification, not only the FFT kernel. An L_N[1/4] claim would require a general analysis over fixed inputs, not merely finite experiments or a GPU speedup.
