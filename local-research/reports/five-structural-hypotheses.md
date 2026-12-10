# Five structural hypotheses: controlled local experiments

## Scope and interpretation

These are finite exploratory tests, not proofs that the hypotheses are false or demonstrations of faster factoring. Observable features use public inputs; known factors and primality labels are used to construct the evaluation data and score results. We explicitly count the data-generation and preprocessing work. The original prompt named ScienceDirect and Springer but did not include specific article URLs, so the references below are relevant primary sources, not assertions about which papers the prompt intended.

The local runs use Python 3.12, NumPy 1.26.4 and SciPy 1.11.4. A project-local virtual environment is in ignored `var/local-research/venv`; dependencies are pinned in `local-research/src/five_hypotheses/requirements.txt`. Output JSON is in ignored `var/local-research/results/five-hypotheses/`. Random seeds, permutations, intervals, chosen feature and sample counts are recorded in the JSON; no timings should be interpreted as asymptotic complexity. The data are generated from scratch rather than sourced from RSA keys. The [combined PR description](../pr-drafts/research-experiments.md) describes the scope.

## 1. Circle segments and shuffled prime gaps

For consecutive primes p_i, p_(i+1), the minor central angle at frequency f is alpha=2*pi*min(frac(f*g),1-frac(f*g)), where g=p_(i+1)-p_i. We use unit-radius minor segment area A=(alpha-sin(alpha))/2. Thus the feature is already a deterministic function of the gap and f; the circular representation adds no new information by itself. The f values 1/30, 1/210 and sqrt(2)-1, four 20,000-integer starting windows, and the largest non-DC Hann-windowed FFT peak divided by total spectral power were fixed before testing. The maximum over all three frequencies and FFT bins is recalculated for each of 999 shuffles of the exact gap multiset, so each interval's reported global p accounts for those frequencies and bins. Its four initial p values were 0.761, 0.140, 0.791 and 0.639; three additional windows at 10^8, 10^9,10^10 had 0.201,0.591,0.144. These are separate interval tests, not a single combined inference.

The initial windows were then used to choose the smallest mean uncorrected frequency p; the selected frequency 1/30 was recorded before three new windows at 10^11,10^13,10^14. Their selected-frequency shuffle p values were 0.175,0.706,0.303; their max-over-frequency p values were 0.064,0.598,0.664. The 0.064 is an unselected-frequency maximum in one of multiple windows, not a validated discovery. Training selection was exploratory, and p values across windows are not combined or adjusted for the number of windows.

There is a useful exact control: permutation *within each original pair of adjacent residues modulo 30* preserves each gap modulo 30 at every position. Hence the f=1/30 segment sequence is mathematically identical under this control. We compute rational phase classes with integer remainders: naive floating multiplication had spuriously changed mathematically equal phases at roundoff scale. For the other two frequencies, the separate transition-conditioned maximum p values over the first seven windows were 0.849,0.211,0.720,0.799,0.715,0.569,0.893. These controls preserve the exact multiset of gaps in each transition class, but are still only one specified family of null models. See `segments.py` and `segment_confirmation.py`. [Szpiro 2007, Physica A](https://doi.org/10.1016/j.physa.2007.05.038) studies Fourier structure in prime gaps, but is not a proof of a factoring speedup.

## 2. Two clocks and Morlet wavelets

Natural-clock observations are prime indicators in 8192 consecutive integers. The second clock uses the cumulative discrete approximation tau(n)=sum 1/log n, binning residuals in equal-width tau bins. Prime-indicator residuals subtract the exact local mean for each block/residue group. The null randomly redistributes observed prime positions inside each 512-integer block and each of the eight unit residues mod 30, exactly preserving each block's prime count in each residue. This conditional control does not preserve all other prime correlations.

Morlet energies are computed at natural scales 32,64,128,256 and approximate corresponding tau scales round(scale/log(midpoint)). The local log is nearly constant inside each chosen window. A joint per-scale statistic is the smaller of the two energy ratios to their pooled observed-plus-null mean; the per-window statistic is the maximum over four fixed scales. The normalization is symmetric across observed data and 999 null replicates. The two clock statistics come from the same data and are not independent confirmations.

The four original per-window max p values were 0.886,0.691,0.484,0.331; three additional disjoint windows at 10^9,10^10,10^12 gave 0.779,0.784,0.407. A fixed training selection (largest mean log joint ratio in the first four windows) chose scale 128. Before computing new results it was frozen for three further disjoint windows at 10^11,10^13,10^14; selected-band ratios were 1.009,0.775,0.714 and one-sided uncorrected p values 0.376,0.801,0.901. The three tests are reported individually; no independence or combined significance is assumed.

As a stricter but differently binned control, modulus 210 with 2048-integer blocks produced per-window max p values 0.763,0.468,0.364,0.368. Because block size also changes, this is a robustness check, not an isolated comparison of moduli. Neither control proves that primes lack other spectral structure. `two_clocks.py` and `clock_confirmation.py` contain the complete implementation.

## 3. Reversible automaton and bit echo

The reversible state is a pair (previous,current) of fixed-width binary rings. Its update is (previous,current) -> (current, previous XOR F(current)), with F(x)=rotate_left(x) XOR (x AND rotate_right(x)). The inverse follows algebraically. Initialize (0,n), advance t, flip the middle bit of the current register, reverse t steps, then count changed bits across both registers. All t=1,...,64 are measured. We also FFT the 64-point error curve and normalize the power into four fixed bands.

Primes and composites were paired without reuse by exact bit length, popcount and n mod 30, removing even numbers and multiples of 3 or 5 in both classes. At width 14 there were 250 pairs; 175 pairs selected one of nine raw/spectral features on training data, and 75 separate pairs evaluated it. The selected raw feature was t=16: holdout mean difference (prime minus matched composite) was 0.307 changed bits, paired sign-flip p=0.5162, with a descriptive bootstrap 95% interval [-0.56,1.20]. A separately training-selected spectral band (FFT bins 25..32) gave holdout difference -0.00494 in normalized power and sign-flip p=0.754. These two holdout tests and extra widths require multiplicity caution; the sign-flip null assumes exchangeability within matched pairs, which is not guaranteed by matching. Widths 12..16 were also explored and none of their separate spectral p values was below 0.1. Those follow-up widths are not a preregistered combined test.

The automaton is one chosen model; a different reversible rule, perturbation or clock could behave differently. The inverse is checked exhaustively for all pairs of 5-bit states. `echo.py` gives the precise rule, data split, FFT and seed. [Alonso-Sanz 2003](https://doi.org/10.1016/S0167-2789(02)00693-0) describes reversible cellular automata with memory; our particular rule and arithmetic experiment are not claimed to be from that paper.

## 4. Modular graph and return probability

For each odd N, use the four equally probable operations x+1, x-1, 2x and 2^(-1)x modulo N. We treat parallel/self edges with their operation multiplicities. Uniform starting states are stationary, so the finite graph's long-time baseline is 1/N. We measure return probabilities at t=4,8,16,32,64; these short measurements do not establish a spectral dimension or an asymptotic power law. In quantum-gravity work a scale-dependent spectral dimension is often defined from the log derivative of return probability; the present graph is an arithmetic toy, not a physical spacetime model. [Return-probability discussion](https://arxiv.org/abs/2612.02009)

Every operation word acts as an affine map x -> a*x+b mod N. The number of fixed x is gcd(a-1,N) if that gcd divides b, otherwise zero. Averaging this exact conditional return probability over 20000 independently sampled operation words is a variance-reduced estimator of the uniform-start return probability. The code counts proper gcds as factor-revealing events; these cannot be silently discarded in a factoring application. If a word has net k doublings minus halvings, a=2^k mod N, so for k!=0 its gcd is gcd(2^|k|-1,N). This links this graph's proper-gcd events directly to short multiplicative orders of 2; b and finite-N effects still affect the return law. Exact affine counts match explicit simulation on all length-four words for four small moduli; a small transition-matrix test also checks the estimator. Consequently, every proper gcd(a-1,N) seen from a word of length at most T is among the deterministic T gcds gcd(2^k-1,N), 1<=k<=T. This is a rigorous reduction for that particular source of factor hits, not an impossibility result for all information in return probabilities or for different graph moves. `short_order_audit.py` tests the 30 held-out 24-bit and 30 factor-disjoint 32-bit semiprimes using T=64: neither group produced a proper factor, after 1920 gcds per group. A positive control N=31*37 returns 31 already at k=5. A failed probe does not imply that neither factor has a short order: both factors could collide in gcd=N.

For the primary comparison, 17 pairs matched p² against p*q (p!=q, nearby q and equal bitlength), and a time was chosen on 11 pairs before evaluating six held-out pairs. The selected time was t=8; the holdout mean difference after subtracting 1/N was -0.000469, paired sign-flip p=0.3636, descriptive bootstrap interval [-0.00132,0.00042]. Six held-out pairs have low statistical power. The pair shares p and different pairs may share factors; this is exploratory, not a general classifier.

A separate control includes 19 squares, five cubes and one fifth power matched to semiprimes of the same bitlength and within 10% of N. A deterministic exact perfect-power baseline separates all 25 without a random walk; on squarefree pq it returns no power. This answers only the constructed labels, not the general hidden-factor problem. `diffusion.py` and `power_controls.py` record exact actions, samples and seeds. [Toffoli and Margolus](https://people.csail.mit.edu/nhm/cam-book.pdf) discuss reversible cellular automata; no physics equivalence is assumed.

## 5. Modular powers and cross-bicoherence

For each semiprime N coprime to 30, form the exact residue sequences 2^t,3^t,5^t mod N, scale to [0,1), skip the first 128 values, and split the next 1024 values into 16 disjoint length-64 Hann windows. Window means are removed. For k1,k2 in {1,...,6}, form normalized cross-bicoherence

```
|sum_w X_w(k1) Y_w(k2) conj(Z_w(k1+k2))|
/ sqrt(sum_w |X_w(k1)Y_w(k2)|^2 * sum_w |Z_w(k1+k2)|^2).
```

This produces 36 candidate features in [0,1], with a nonzero finite-window baseline. The selected feature is the largest absolute training correlation with the oracle label |log(p/q)|. The 60 training and 30 held-out 24-bit semiprimes are stratified equally across three factor-bit groups; no prime factor appears in more than one input. All factors of 30 further 32-bit transfer semiprimes are disjoint from all earlier inputs and from one another. Signal extraction sees only N. A phase-surrogate control randomizes Fourier phases independently per channel and window while retaining each window's magnitudes. Additional public baselines include log(N) and residue phases modulo 30,7,11, with the baseline selected only on training data.

For seed 505, the training-selected triplet was (4,1,5), with train correlation -0.320. The 24-bit holdout correlation was +0.040 and two-sided label-permutation p=0.8284; the 32-bit transfer correlation was -0.00546, p=0.978. On the 24-bit holdout, linear prediction from the selected feature had mean absolute error 0.915 in log-ratio units, versus 0.885 for the constant training-mean baseline; on 32-bit transfer these were 0.918 versus 0.889. These estimates use small controlled datasets and are not upper bounds on all extractable information. The significance test assumes label exchangeability within the constructed evaluation set; p values for the separately tested 24-bit and 32-bit sets are not pooled.

A second encoding maps each modular residue to the unit circle exp(2*pi*i*residue/N) and uses a complex FFT; its triplet is independently selected on the same training inputs. For seed 505 it selected (5,5,10): 24-bit holdout correlation -0.117 (p=0.5328), and 32-bit transfer correlation -0.235 (p=0.2106). Its 24-bit holdout MAE was 0.910 versus 0.885 for the constant training-mean baseline; on 32-bit transfer it was 0.882 versus 0.889. This small transfer difference is descriptive and was not a prespecified significance test. The ten additional re-splits of this encoding also produced no p<0.05, but overlap and multiple encodings preclude treating these follow-ups as independent experiments.

The mean selected holdout bicoherence was 0.238, versus 0.216 for the phase surrogate. A nonzero number alone does not imply factor information. A synthetic positive control demonstrates that the implementation detects a planted 2+3=5 phase relation. Ten further fixed-seed re-splits yielded no uncorrected held-out p<0.05, but input sets overlap across re-splits and these follow-ups were exploratory, not ten independent validations. These finite windows probe very small fractions of possible modular periods. Each input requires 3456 modular multiplications before FFTs, plus feature selection, generation and all repetitions; no claim is made for 32-bit findings on RSA sizes. `bispectrum.py` records the models, control and factor-disjoint split. [Basti et al. 2024](https://doi.org/10.1038/s41598-024-57014-0) describes cross-bicoherence in a different scientific application.

## Reproduction

Run from the root of this local checkout:

```sh
python3 -m venv var/local-research/venv
var/local-research/venv/bin/python -m pip install -r local-research/src/five_hypotheses/requirements.txt
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m unittest discover -s local-research/tests -p 'test_five_hypotheses.py'
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m five_hypotheses.segments --permutations 999
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m five_hypotheses.segment_confirmation
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m five_hypotheses.two_clocks --permutations 999
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m five_hypotheses.clock_confirmation
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m five_hypotheses.echo
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m five_hypotheses.diffusion --walkers 20000
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m five_hypotheses.power_controls
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m five_hypotheses.short_order_audit
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m five_hypotheses.bispectrum
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m five_hypotheses.bispectrum --encoding unit-circle --output var/local-research/results/five-hypotheses/bispectrum-unit-circle.json
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m five_hypotheses.summary
```

The confirmation scripts choose and save the band/frequency from the preceding training JSON before calculating their fresh windows. Additional commands for exploratory gap holdouts, modulus-210 controls, echo widths and resplits are exposed by each module's `--help` and were run into distinct JSON files. No output file in `var/` is required as application data; it is reproducible local experiment data.

## End-to-end factoring implications

All five constructions are efficiently expressible for selected finite samples, but none proves a useful per-input factor-recovery rate, complete reconstruction, or expected bit work L_N[1/4,O(1)]. In particular, prime tables for arbitrary large intervals, full period FFTs, walk sampling, signal-generation repetitions, feature selection, false positives and any use of factors in dataset construction must be charged. Observed absence of significance does not establish a universal impossibility. The most concrete next test is a predetermined N-only graph word or modular-power feature whose factor-recovery procedure is specified first, then evaluated on fresh factor-disjoint inputs at larger sizes with a direct baseline and all failed attempts counted.
