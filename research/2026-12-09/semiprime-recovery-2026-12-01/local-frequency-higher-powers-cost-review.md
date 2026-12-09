# Whole review of higher local-frequency powers

2026-12-06. Result: **PASS**, with no correction requested.

I read the entire final subject `/Users/sasha/rumor/semiprime-recovery-2026-12-01/local-frequency-higher-powers-and-resonant-rows.md`: 7,327 bytes, SHA-256 `c8e0fb8aab06809ba5d85bb9122b88007d9507afb7ea1ca8d3203da0c616f306`.

Contribution disclosure: I supplied the preceding powered-row evaluation and rejection-cost derivation. This is therefore a contributor review of that part, not an independent derivation of the entire note. I separately checked the complete resonant-row argument and its application to the statistic. The main file was not edited.

The factored-row divisor formula, repeated-squaring precision, accepted mass, and expected cost H/Z_t are correct. Exact comparisons charge all precision refinements and failed proposals. Jensen's use of the earlier Z_1 lower is on the cited sampler's public guard; the stated asymptotic parameter range eventually satisfies it. No quarter-cost acquisition for growing t is inferred from that invoice.

For the statistical argument I checked the following points. On a resonant row, every admitted numerator up to L has nonnegative real part, and the selected nondividing primes each contribute at least 1/(8eV) to that real part. The prime count and deletion bound give the displayed 1/(64e log V) contribution. The entire omitted geometric tail is at most (log V)^(-4), yielding (3) for sufficiently large V. Thus neither primitive gates nor wraps are dropped.

The phase kN/x has second derivative comparable to k/H on [H,2H], with absolute comparison constants. The finite discrepancy bound with K=floor(H^(1/3)) therefore has error O(H^(2/3)), uniformly for the actual fixed-input sequence. The arc length is exactly 1/(3L). Removing at most eight multiples of the two balanced prime factors is valid. The positive weight minimum and (3) give (5), including its positive-part convention. In the range (2), L=o(H^(1/3)) uniformly, and the losses log V and 2t(log log V+O(1)) are o(log H). Hence the coprime contribution really is H^(1-o(1)). The total proper-gcd numerator is O(1), so the claimed H^(-1+o(1)) readout bound follows.

The asymptotic threshold may depend on the fixed constants c_1,c_2,C_t. The discrepancy constant itself is absolute. The proof does not extend its conclusion to small or arbitrary widths, other readouts, combinations of samples, or general factoring algorithms.

Completed local input rechecked: `exact-local-angular-frequency-power-sampling.md`, 9,025 bytes, SHA-256 `386ffacb35b2b4043a8c3d8ced58f10d528d247d31ab3389fc757761295ea74b`. I had read that source in full for this application.

External reading was bounded to the actual imports: [DLMF 27.2.3](https://dlmf.nist.gov/27.2.E3), including its identification as the prime number theorem; [Elkies statement II and its proof, PDF pages 1–2](https://people.math.harvard.edu/~elkies/M259.02/vdc.pdf); and [Montgomery–Vaughan Theorem 16.3 and its proof, printed pages 558–559](https://public.websites.umich.edu/hlm/math775/ch16.pdf#page=6). These supply the stated classical estimates. This is not a new proof of the prime number theorem or a formal verification of the imported sources.

No rough-row source/count proof was written or adopted; the earlier prospective handoff is not an input. No factoring or source instance, numerical experiment, build, Git operation, or stopped-task material was used. This review changes neither the subject nor any previously completed source.
