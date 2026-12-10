# Distributed sampling baseline for semiprimes

## Question and hypothesis

Can a publicly computable sampling predicate expose factor-dependent information often enough to help construct useful relations? As a baseline, distribute independent uniform samples of a in {1,...,N-1} across workers and test gcd(a,N). This is analogous to pooling hit counts in a Monte Carlo area estimate. It is not a proposed L[1/4] algorithm. Here “distributed” means separate pseudorandom streams, not a change of numeral base.

For distinct primes N=pq, exactly (q-1)+(p-1) sampled values yield a proper factor. Hence the success probability per draw is s=(p+q-2)/(N-1). With independent draws, T samples yield an expected Ts hits and probability 1-(1-s)^T of at least one. For balanced semiprimes s=Theta(N^-1/2), so constant success requires Theta(sqrt(N)) total draws. Pool counts by summing hits and draws, not by averaging unweighted worker rates. Multiple workers reduce elapsed time only under a parallel execution model; they do not reduce the number of draws.

## Experiment

Run from the repository root, using Python 3 and only the standard library:

```sh
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/src/distributed_gcd_sampling.py --p 101 --q 113 --workers 4 --samples-per-worker 10000 --seed 42
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/src/distributed_gcd_sampling.py --p 1009 --q 1013 --workers 8 --samples-per-worker 250000 --processes 4 --seed 42
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m unittest discover -s local-research/tests -p 'test_distributed_gcd_sampling.py'
```

Worker streams run sequentially by default; `--processes` distributes them over local CPU processes. For a fixed seed and number of workers, results are identical regardless of process count. The program reports per-worker counts and their pooled total, observed hit rate, exact theoretical rate, expected hit count and independent-draw probability of any hit. Seeds are reproducible, not cryptographic. The supplied factors are used to construct the input, validate it, and calculate the theoretical baseline; this setup cost and oracle knowledge are not part of a factoring algorithm. Primality is checked by trial division, so use small demonstration inputs. A hit is verified using the public gcd predicate, with no factor knowledge required for that predicate.

One local benchmark with 2,000,000 samples in eight streams took 0.484 seconds with one process, 0.248 with two, and 0.131 with four, including process startup. All three produced the same 3,838 hits. These are single measurements on this machine, not a general performance guarantee; short runs may be slower with extra processes. Total sampling work remains unchanged.

## CUDA benchmark

An optional separate benchmark implements the same public gcd predicate on CUDA and on one CPU core using the same index-based deterministic pseudorandom stream. It accepts distinct primes up to 65535 and up to one billion samples; it is a fixed-width toy, not a large-integer GPU factorer. The factor inputs are an evaluation oracle and do not provide a general factoring algorithm. The GPU and CPU results can be checked exactly against each other, but the GPU generator is different from Python's, is not cryptographic, and its pseudorandom draws are not a proof of statistical independence. Rejection sampling avoids simple modulo bias under the ideal uniform-word model.

```sh
mkdir -p var/local-research/bin
/usr/local/cuda/bin/nvcc -O3 -std=c++17 local-research/src/distributed_gcd_cuda.cu -o var/local-research/bin/distributed_gcd_cuda
var/local-research/bin/distributed_gcd_cuda cpu 1009 1013 20000000 42
var/local-research/bin/distributed_gcd_cuda gpu 1009 1013 20000000 42
```

On an RTX 4090 Laptop GPU, one 20-million-sample run took 1.177 s on one CPU core and 0.153 s on the GPU, with 39,789 hits in both. The GPU figure includes CUDA initialization, allocation, transfer and synchronization; times vary with machine load. This compares one CPU core with one GPU, not the earlier multicore Python run, and does not establish a speedup for arbitrary-precision arithmetic. At 10,000 samples GPU initialization dominated (0.138 s versus 0.00036 s CPU). Neither experiment changes the asymptotic number of required samples.

Compare balanced prime pairs of increasing size, keep the total number of draws fixed when comparing worker counts, and repeat with different seeds. Compare observed counts with the predicted expectation rather than treating one run as evidence of a new asymptotic law. Varying the worker count changes the streams, so identical hit counts are not expected. Small experiments cannot establish an asymptotic complexity bound.

## Next research step

Specify a new publicly computable predicate or relation generator, with its input distribution, bit cost and output verification. Measure its factor-producing or useful-relation rate against the gcd baseline, including rejected trials, setup, shared data, any recursive factoring and reconstruction. A candidate for L_N[1/4,c] needs an end-to-end expected-work argument at that scale, including a lower bound on useful success probability for each fixed input; any planted or smaller-input source must also show how compatible relations are acquired in the same field. Merely subdividing the samples cannot supply that improvement.

## Draft pull request

**Title:** Add distributed semiprime sampling baseline

**Body:** Add a reproducible toy experiment for pooling gcd hit counts across independent worker streams. For distinct semiprime factors it compares the measured rate with the exact per-draw probability and tracks total samples, clarifying that parallel sampling does not itself improve total work. Includes deterministic tests for the exact small-input probability, pooled accounting and input validation. This is a baseline for evaluating future relation generators, not a claim of improved factoring complexity.
