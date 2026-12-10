# Period aggregation and dimensional experiments

## Scope

These are small, local experiments on public semiprimes. The target is a complete classical factorer at L_N[1/4,O(1)], with every attempt, setup, recursion and reconstruction charged. None of the experiments proves or demonstrates that bound. They separate (1) exact structure, (2) efficiency of obtaining it from N, and (3) empirical performance at tiny sizes. Fixed examples and factor-labelled oracle formulas are not estimates for RSA-sized inputs.

## Exact correlation and dimensions

For odd distinct N=pq, define u_N(x)=1 when gcd(x,N)=1. An individual point is public and cheap. For fixed offsets H, the full-period count C_H=sum_{x mod N} product_{h in H} u_N(x+h) equals

```
(p - number of distinct residues in H mod p)
* (q - number of distinct residues in H mod q).
```

This follows from CRT. For H={0,...,d-1}, and d<min(p,q), C_d=(p-d)(q-d)=N-d(p+q)+d². Exact C_d yields p+q, hence factors; conversely the factors compute C_d. Multiple dimensions in this particular family do not introduce independent information: they reuse p+q. Independently repeating the two-offset experiment on d coordinates yields C_2^d and has N^d grid points if enumerated directly. These are statements about these constructed observables, not a general impossibility result for multidimensional methods.

A block [a,b) can be counted in at most d²+2d CRT inclusion-exclusion terms if p and q are known. `correlation_blocks.py` verifies this against public gcd enumeration, including repeated offsets and intervals crossing periods. It uses p,q as an explicit factor oracle; its short formula is therefore not a public-input shortcut. The public direct version scans the entire block. For N=11413, C_1=11200, C_2=10989, C_3=10780 and C_4=10573; direct whole-period counts use 11413 points with 11413, 22613, 33602 and 44382 gcd calls respectively.

For C_2 the signal itself returns a factor as soon as either gcd(x,N) or gcd(x+1,N) is proper. With uniformly random x, for odd distinct primes the success probability is [N-C_2-2]/N: the two excluded events are x=0 and x=-1, where a gcd equals N. A method that samples these gcds should keep the factors instead of discarding them and estimating C_2. `correlation_sampling_search.py` implements that baseline.

The complete DFT of u_N is a Ramanujan sum. For k coprime to N its exact coefficient is 1. For a nonzero k divisible by p or q it is respectively -(p-1) or -(q-1); k=0 has coefficient phi(N). Thus a nontrivial peak label itself gives gcd(k,N), while all unit labels have the same coefficient. The direct FFT must first construct N inputs; knowing a compact point function does not supply a cheap peak sampler. `ramanujan_spectrum.py` checks the formula numerically against factor-oracle values.

## Period aggregation and certificates

Pollard's p-1 method makes M=lcm(1,...,B) compactly from maximal prime powers <=B and computes gcd(a^M-1,N). It can succeed if the order of a modulo one factor divides M but its order modulo the other does not. A sufficient condition for the first order is that p-1 divides M, not merely that the prime divisors of p-1 are <=B: prime powers matter. [Handbook of Applied Cryptography, chapter 3](https://cacr.uwaterloo.ca/hac/about/chap3.pdf)

With unit base a, gcd=1 exactly certifies that neither prime-factor order divides M for that base; gcd=N certifies a^M=1 modulo both factors; a proper gcd is itself a verified factor. It says nothing universal about other bases or bounds. `period_certificates.py` makes a certificate and independently recomputes it; verification costs roughly the original computation. Nonunit bases are classified separately and may directly reveal a factor.

For factor-known evaluation only, if A=gcd(M,p-1), B'=gcd(M,q-1), exact counts among the (p-1)(q-1) unit bases are:

```
no hit:   (p-1-A)(q-1-B')
p only:   A(q-1-B')
q only:   (p-1-A)B'
collision: A B'
```

Cyclic finite-field groups and CRT establish this; `period_outcome_law.py` exhaustively checks small cases. For N=11413 and bound 10 the counts are 4480, 1120, 4480 and 1120 respectively among 11200 unit bases. The formula requires the unknown factors and is not an efficient public predictor.

A collision is not necessarily the end of the search. `period_collision_recovery.py` splits M=2^s*d and checks gcd(a^(2^j*d)-1,N) at every intermediate j. For N=11413, bound 25, both base 2 and base 3 end at gcd=N; base 2 fails to split while base 3 exposes 101 along its chain. A single observed collision does not prove that M is a common multiple of every unit order. If a valid multiple of Carmichael's lambda(N) is supplied, a known randomized square-root reduction can factor semiprimes; acquiring such a multiple with short bit length is the unresolved cost. [Randomized reduction using a multiple of Carmichael's function](https://drops.dagstuhl.de/opus/volltexte/2023/18332/pdf/LIPIcs-ITC-2023-4.pdf)

For the ordinary 40-case toy set, bound 100 and budgets of 1, 4 and 16 independently sampled bases yielded 15, 16 and 17 successes, costing 40, 113 and 390 attempted bases in total. On 30 deliberately oracle-selected pairs whose p±1 and q±1 each have a prime factor >300, the same budgets at bounds 100 and 300 yielded 0 successes; these are finite observations, not proofs about all bases.

## Algebraic dimensions and explicit failures

`lucas_period_factor.py` implements a second group representation (Lucas V sequences, Q=1). When the discriminant is a nonresidue modulo a prime, its associated norm-one group has order p+1; this is Williams' p+1 method, not a new algorithm. It can also pick up p-1 behaviour in split cases. [Williams, A p+1 method of factoring](https://cir.nii.ac.jp/crid/1360011143837781120)

`elliptic_curve_factor.py` uses random affine elliptic curves and detects noninvertible denominators; `montgomery_ecm.py` uses x-only projective Montgomery arithmetic and checks projective Z. An elliptic curve is one-dimensional as an algebraic variety, though its usual coordinates are two-dimensional. Curves and seeds are drawn differently, so their small-run comparison is not a controlled implementation-only speed comparison. Both are toy stage-one ECM implementations; randomized curves, singular choices, failed attempts, gcds and point operations are counted. The underlying ECM idea is due to [Lenstra](https://annals.math.princeton.edu/1987/126-3/p09).

In one fixed set of 40 small balanced semiprimes at B=100: p-1 found 17, Lucas found 13, affine ECM with at most ten curves found 40, and Montgomery ECM with at most ten curves found 40. The success counts are not equal-work comparisons; each method has different cost and the sample is tiny. Pollard rho, run with a 100000-step cap, also found 40. The deliberately selected 30-case p±1-hard set is labelled with factor knowledge; p-1 and Lucas with bound 100 found 0, as did their elementary stage-two variants with upper bound 300. Affine ECM with ten curves found 29, and rho found 30. This illustrates changed group order, not a general complexity result.

`period_stage2.py` additionally searches one larger prime divisor of a group order. A batch parameter combines stage-two residues before one gcd and rechecks individual terms on a multi-term gcd=N collision; the rechecks and extra modular products are included. In 40 toy inputs with B1=30,B2=300, p-1 stage two found 24 for each batch size 1,4,16,64; median gcd calls were 43,12.5,5,3. In the sampled run, a batch of 64 incurred additional work and was slower than a batch of 4. This is a straightforward stage-two scan, not an optimized production stage two.

## Hierarchy and polynomial blocks

`hierarchical_factor_experiment.py` multiplies candidate integers modulo N in blocks and takes one gcd per block, splitting collisions. This reduces gcd calls but still multiplies each candidate. On N=1000036000099, a 256-wide block used 3907 gcds and about one million modular multiplications, compared with about 500002 divisions for a direct odd scan. The Python timing is workload-specific and direct trial division was faster in this example.

`polynomial_block_factor.py` writes candidates in a 2D grid x=2+jB+i, constructs Q(X)=product_{i=0}^{B-1}(X+i), evaluates it at all giant-step positions using monic polynomial product/remainder trees over Z/NZ, and checks block gcds. A collision is replayed with individual gcds. This is a schoolbook toy implementation; it pays quadratic polynomial arithmetic and is not an implementation of fast asymptotic multipoint arithmetic. It was slower than direct odd trial division in the small tests. Known fast polynomial techniques underlie the deterministic ~N^(1/4) Strassen-type bound; N^(1/4) is not L_N[1/4]. [Harvey, Faster deterministic integer factorization](https://www.ams.org/mcom/2014-83-285/S0025-5718-2013-02707-X/S0025-5718-2013-02707-X.pdf)

## Factor-sum CRT sieve

`factor_sum_residue_sieve.py` uses public small-prime residues of u+N/u mod ell to filter possible even factor sums before a square-discriminant test. The specified finite interval covers q<2p, but does not guarantee all factor ratios. Sieve table generation, CRT merges, progression ordering, candidate checks and unsuccessful searches are included. In 40 fixed balanced toy cases, ascending-order CRT filtering had median 19.5 square tests versus 714 direct tests, but median time was approximately 137 microseconds versus 74 microseconds on the recorded run. These are tiny exploratory benchmarks; the timings vary and the count improvement does not imply a complexity improvement. This is related to the repository's existing [sieved sampling benchmark](https://github.com/sashakolpakov/wimmelbilder/blob/a33367d68a72ae601455b01ccdd9b9d6975db3b6/research/2026-12-09/semiprime-recovery-2026-12-01/sieved-sampling-benchmark-for-a-factor-sum-reading.md).

## GPU and fixed-width limits

`correlation_cuda.cu` evaluates every point of the correlation on CPU or GPU, exactly for N<=10^9, and includes GPU startup and transfers. For N=100160063 and dimension 2 the direct CPU and GPU both returned 100120035; a single run took 7.96 s and 0.173 s respectively. The GPU has not reduced the N sample requirement. A dimension-4 run returned 100080015 on both, with CPU 23.45 s and GPU 0.145 s; durations vary and include initialization. This is a single-core-versus-GPU throughput measurement, not a multicore or large-integer factorization comparison.

`period_batch_cuda.cu` runs the same p-1 test across many independent indexed pseudo-random bases, using N<=2^32-1 so modular 64-bit products cannot overflow. The CPU and GPU agree exactly on counts, though parallel execution may report a different first verified factor. At N=100160063, B=100, one million bases gave 7659 factor hits, 1 collision and 992340 misses on both; one measured CPU run took 0.881 s and GPU 0.137 s including setup and transfer. This is a forced full-batch throughput comparison; a practical factorer could stop as soon as one factor is found. The pseudorandom generator is deterministic, non-cryptographic, and not a proof of independence. Small fixed-width results do not establish throughput for multiprecision RSA-sized integers.

## Reproduction

All paths below are relative to the repository root. Python 3 and NumPy are required for spectral checks. CUDA builds are optional; outputs and saved benchmark JSON remain in ignored project-local `var/`.

```sh
mkdir -p var/local-research/bin var/local-research/results/benchmarks
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m unittest discover -s local-research/tests -p 'test_*correlation*.py'
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m unittest discover -s local-research/tests -p 'test_*period*.py'
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m unittest discover -s local-research/tests -p 'test_*elliptic*.py'
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m unittest discover -s local-research/tests -p 'test_montgomery_ecm.py'
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/benchmarks/benchmark_group_dimensions.py > var/local-research/results/benchmarks/group-dimensions-benchmark.json
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/benchmarks/benchmark_hard_periods.py > var/local-research/results/benchmarks/hard-period-benchmark.json
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/benchmarks/benchmark_multibase_period.py > var/local-research/results/benchmarks/multibase-period-benchmark.json
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/benchmarks/benchmark_factor_sum_sieve.py > var/local-research/results/benchmarks/factor-sum-benchmark.json
/usr/local/cuda/bin/nvcc -O3 -std=c++17 local-research/src/correlation_cuda.cu -o var/local-research/bin/correlation_cuda
/usr/local/cuda/bin/nvcc -O3 -std=c++17 local-research/src/period_batch_cuda.cu -o var/local-research/bin/period_batch_cuda
```

## Open research target

The main target in the repository is a paid source of useful relations in a common algebraic structure. A genuine L_N[1/4] contribution needs a construction with a quantified per-input useful-relation probability, initialization and rejection costs, complete recursive operands, dependence management, and verified reconstruction. The current experiments supply cost baselines and exact finite identities only. The repository's [balanced Fourier-period note](https://github.com/sashakolpakov/wimmelbilder/blob/a33367d68a72ae601455b01ccdd9b9d6975db3b6/research/2026-12-09/semiprime-recovery-2026-12-01/balanced-period-fourier-reduction.md) similarly identifies classical acquisition of the required conditional Fourier sample as open; having a compact spatial sampler does not provide it for free.

## A concrete conditional quarter-scale target

Let Q(N)=(log N)^(1/4)(log log N)^(3/4), and consider an algorithm with a fresh epoch operating on one fixed input N. A sufficient (not currently established) interface is:

1. It constructs and stores all common-field or other shared state at expected cost at most A(N)=exp(O(Q)).
2. Conditional on every past history within the epoch, one fully charged proposal costs at most P(N)=exp(O(Q)) in conditional expectation, and returns a verified compatible relation with probability at least s(N)=exp(-O(Q)). Any alternative factor returned is verified immediately. Rejected proposals and all recursive work are included in P.
3. At most K(N)=exp(O(Q)) accepted compatible relations are required. Reconstruction and checking cost at most R(N)=exp(O(Q)), including a failure result.
4. Conditional on any prior failed epochs, a complete epoch produces a verified proper factor with probability at least t(N)=exp(-O(Q)). This explicitly includes dependence between relations, nontriviality of readout and all failure modes.

The expected cost per epoch is at most A+K*P/s+R: the conditional lower bound on each proposal's success gives a geometric tail for the waiting time, without requiring proposal independence. The conditional probability bound on successful epochs similarly gives a geometric tail, so total expected cost is at most (A+K*P/s+R)/t=exp(O(Q)). A fixed input has a verified-output, zero-error procedure under these assumptions. These four bounds are research obligations, not conclusions of the experiments; in particular a single planted point, an individual spectral peak or a polynomial readout does not furnish them. The common-field compatibility and the conditional success rate are where the repository's existing critical path remains open.

## A signed spatial source versus a paid Fourier readout

The repository's balanced-period note describes a public signed sampler for an ideal factor-dependent character. `signed_spatial_fourier.py` implements and audits a finite version. For odd semiprime N, a public d with Jacobi(d,N)=-1 has opposite Legendre signs at p and q. Name r the factor at which d is a square; this naming uses the factors only for validation. A random bit b and uniform x mod N produce d^b*x² mod N; subtracting the uniform spatial law gives the signed measure chi_r(x)/N. The code samples the positive and negative arms with weights +2 and -2. Constructing d and keeping any nonunit gcd must be charged in an actual algorithm; the small audit supplies d and counts factor hits rather than pretending those hits are unavailable.

For this ideal signed law its full DFT is supported on nonzero multiples of the other prime, and the magnitude of every supported coefficient is 1/sqrt(r). The audit computes the entire N-point distribution and FFT, then checks the result using known factors; this is not a cheap public way to locate the support. A direct Monte Carlo estimate at one frequency chosen with factor-oracle knowledge is also shown. At N=143, d=5 and 20000 signed samples, the ideal peak magnitude is 1/sqrt(11); the audit's samples exposed a proper gcd 2974 times. A useful all-input algorithm would need a public, fully paid way to select or sample the hidden Fourier labels without this oracle and account for precision, rejected samples and useful-factor probability. The finite signed spatial source does not itself supply the Fourier-power or conditioned-bin sampling required by the existing research note.

```sh
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/src/signed_spatial_fourier.py --p 11 --q 13 --d 5 --samples 20000
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m unittest discover -s local-research/tests -p 'test_signed_spatial_fourier.py'
```

## Finite cross-check

`PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/benchmarks/audit_small_semiprimes.py` exhaustively checks 276 products of distinct odd primes <=100. The two stage-two batch sizes agreed on whether a factor was found for each input and both modular/Lucas modes, every returned factor divided N, and the schoolbook polynomial method returned a verified proper factor for all 276. For small inputs it also checked 3176 Jacobi-minus-one quadratic correlation identities. The bounded affine and Montgomery toy searches returned factors on 276 and 275 inputs respectively with three curves and the fixed seed. This audit checks implementation consistency on finite inputs, not theoretical complexity or general success probabilities.

## Factor-size controls

`benchmark_bit_scaling.py` selects ten balanced toy pairs at each of five prime bit lengths (16,20,24,28,32) with a fixed seed; `benchmark_unbalanced_semiprimes.py` uses ten pairs at each nominal factor-bit split 16+40,20+36,24+32,28+28. Primality of the generated factors is checked using fixed deterministic Miller–Rabin bases valid below 2^64; actual products may have one fewer bit than the nominal sum. Search methods receive only N. All fixed caps and failures are reported in JSON, including setup; median times include capped runs and are machine-dependent.

For one such 56-bit-nominal run with B=300 and at most ten Montgomery curves, success counts were 10/10, 9/10, 9/10, 4/10 as the smaller-factor size increased from 16 to 28 bits. Rho at a 100000-step cap succeeded on 10/10 in each group. This tiny seeded sample illustrates the need to test both balanced and unbalanced inputs; it is not a scaling law or a comparison at equivalent operation budgets.

The reproducible `benchmark_period_batch_cuda.py` repeats the forced million-base comparison for five seeds. The observed median was 0.889 s on one CPU core and 0.131 s on the GPU; the complete outcome histograms matched in all five runs. This remains a full-batch fixed-width throughput comparison, not time-to-first-factor or an asymptotic result.

A second seeded control (`benchmark_scaled_statistics.py`) uses 50 pairs per factor size, sampled by choosing an odd integer then taking the next prime; this is not uniform sampling of primes. With fixed B=300, at most ten Montgomery curves and a 100000-step rho cap, the verified success counts were:

| Bits per factor | p-1 | Lucas | Montgomery ECM | rho |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 32/50 | 35/50 | 50/50 | 50/50 |
| 24 | 4/50 | 8/50 | 45/50 | 50/50 |
| 32 | 0/50 | 0/50 | 11/50 | 49/50 |

Each factor is checked. These are different operation budgets and one seed per input; the cap is counted as a failure. The table illustrates why fixed small bounds do not establish success for increasing input size; it is not an asymptotic comparison.

## Multiple modular coordinates and reconstruction

Another direct interpretation of changing numerical bases is to encode C_2 in several pairwise-coprime moduli. `crt_count_dimensions.py` computes its residues modulo consecutive small primes until their product exceeds N, then reconstructs the unique C_2 in [0,N] by CRT. For N=11413, six coordinates modulo 2,3,5,7,11,13 give residues 1,0,4,6,0,4; their modulus product is 30030 and reconstruction gives C_2=10989. The factors then follow from the earlier quadratic identity.

This works because the coordinate residues already contain the required information. In the actual experiment each residue is evaluated by gcd enumeration. Sharing the pass requires 11413 samples and 22613 gcd calls; evaluating the six coordinates separately takes 68478 samples and 135678 gcd calls. Modular updates, CRT work, prime generation and elapsed time are reported separately. If every coordinate could instead be computed from public N with a proved exp(O(Q(N))) total expected bit cost, and the number and size of coordinates remained polynomial in input bits, CRT would give a quarter-scale factoring algorithm. No such efficient coordinate source is constructed here; writing down the coordinates is not enough.

## Precision of the naive Monte Carlo correlation

`correlation_estimation_study.py` samples x uniformly and independently with replacement, computes both gcds and estimates C_2 as N times the observed joint-unit rate. With C_2/N=pi, the ideal unrounded estimator has standard deviation N*sqrt(pi*(1-pi)/m). For balanced p,q of order sqrt(N), pi=1-Theta(N^-1/2), so this standard deviation has order N^(3/4)/sqrt(m). Requiring this particular estimator's standard deviation to be O(1) thus requires m=Omega(N^(3/2)), with that order sufficient for a constant standard deviation; this is a variance calculation for that estimator, not a lower bound for all approximate or structured algorithms. Full deterministic counting takes N samples, and the proper gcds encountered while sampling can be used immediately.

For N=11413 and 50 seeded repetitions, 100000 samples per run produced the exact correlation by naive rounding in 2 runs; all 50 runs contained a direct proper gcd. With 100 samples, no correlation estimate was exact and all 50 runs happened to contain a proper gcd. These are small finite measurements, and a real factorer should stop as soon as the proper gcd appears rather than consume all samples.

In the running example N=101*113, base 2 and B=10, M=2520. The order of 2 modulo 101 is 100, while its order modulo 113 is 28. Thus 28 divides M but 100 does not, and gcd(2^M-1,N)=113. Note that 113-1=112 does not divide M: divisibility of the full p-1 is sufficient but not necessary, since the base's order can be smaller. The displayed orders use known factors for the explanatory audit; the algorithm does not know them in advance.
