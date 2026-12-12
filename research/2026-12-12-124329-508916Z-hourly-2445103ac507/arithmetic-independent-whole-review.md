# Independent proof and finite-control review

Public-clear review of `exceptional-moduli-for-the-first-quadratic-mean-square-deviation.md`, 8440 bytes, SHA-256 `6571032a5a949d10e2e2eae4e6c1549a62b52847aca413ba741a9d9186413258`.

Result: PASS. I read the complete final source and the cited ranked-divisor construction. No mathematical correction is requested. The final formulation correctly includes `sqrt(gamma)` in the shell exponent; merely increasing the pad size would not preserve the conditional support-density argument with an absolute shell constant for arbitrarily small gamma.

## Mathematical checks

The original ranked pad has `M<=n^(1/4)`, so a gcd with M cannot equal the composite n. The prime construction, subset-ratio net, and ranked divisor algorithm are used at their stated scope. Conditioning on the completed pad fixes K. Uniform distinct prime draws followed by sorting give uniform unordered pairs. Unique factorization makes their products injective. The sampled moduli lie in a constant number of dyadic intervals. Dividing the allowed exception count by the number of sampled products gives exactly the first bound in (2); `nK=O(n^(9/4))` gives its second bound. With `a=ceil(3/gamma)+2`, its exponent is strictly negative with a fixed margin. This is a conditional bound uniform in the acquired pad, so averaging over setup is valid.

The modulus size satisfies `log w <= (2a+9/4) log n + O(1)`. Since k is bounded below by an absolute constant times `sqrt(log n)` for large inputs and `gamma*a` is bounded, one absolute sufficiently small c_* makes the actual dyadic eta fit (1). The final theorem requires the accuracy guarantee at every selected index of each good modulus. It does not substitute an average over indices. Independent amplification and a union bound along the adaptive search are therefore justified, under the explicitly uniform call cap.

For the correction, `(n,kappa)=1` and `w=n*kappa` imply that a pair with neither gcd proper has exactly one coprime operand. That operand is a divisor of kappa, and may be either smaller or larger than sqrt(w). With H=floor(sqrt(j^2-w)), its exact allowed interval is `[j-H,j+H]`. There is no factor of one half. The four choices of whether each new prime occurs in the operand give four interval queries, equivalently eight cutoff ranks. This remains valid for repeated native prime powers and square n, since the new modulus is nonsquare.

For existence, the sorted larger random prime is attached to q in the proof. Then `qR1/(pR2)` lies in `[1,2n]`, and a positive odd s up to the paper's S suffices. The pad ratio gives the displayed entering pair, a proper gcd p, and the required half-sum bound. The useful count after correction is nondecreasing. Its first new pair is determined by its sum and product, so the binary search returns an explicitly verified proper divisor when all readings are correct.

For (3), a failing modulus has a factor pair with gap at most `O(sqrt(X)*exp(-b*sqrt(log X)/2))`, giving the stated upper exponent. For the lower bound, the ordinary prime number theorem supplies `gg sqrt(X)/log X` primes in the fixed interval `[sqrt(X),1.1sqrt(X)]`. Cauchy--Schwarz across the proposed short pieces gives `gg X*exp(-b*sqrt(log(2X))/2)/log^2 X` distinct unordered pairs; subtraction of the identical-prime terms is lower order. Each product is distinct, belongs to `[X,2X)`, is odd and nonsquare, and has an integral half-sum in the required shell. Taking logarithms gives (3). No prime-density theorem inside each short piece is being assumed.

## Prespecified exact finite controls

The first protocol was saved before running its checker. It uses the explicit finite pad B=9 and primes (19,13,11), seven declared native fixtures, and the 23 primes in `[128,256]`. Primality, coprimality, superincreasing ratios and ranked-prefix order are checked directly. This small pad and auxiliary band deliberately differ from the asymptotic prime construction and `Y=n^a`; the finite tests concern the exact structural identities and sampling support after those hypotheses have been verified.

The original protocol followed the earlier request's `ceil(log_3(2n))+2` rule for S. Its separate final-parameter supplement was frozen before a second execution. That supplement uses the final paper's `+1` rule and only positive odd s. Checker labels R1<R2 reverse the paper's names, but place the smaller prime on the p operand exactly as in the final proof. All original files and results were preserved unchanged.

The final-parameter suite passed and replayed byte-for-byte:

- 1,575 ranked-prefix comparisons against independently sorted divisor lists;
- 1,771 uniform unordered-product injectivity and near-window coverage cases, corresponding to 3,542 ordered draws;
- 645 factor-pair jump controls and 1,332 two-sided rank-correction comparisons;
- 121 trivial pairs whose coprime operand is below sqrt(w), and 131 above it;
- 21 single-modulus binary-search receiver tests, using 486 main-energy calls perturbed by alternating errors +1 and -1, each returning a verified proper divisor;
- exact synthetic exceptional probability `37/253`, maximum sample atom `1/253`, and dyadic exceptional-numerator upper bound `74/253` including off-support exceptions.

The original +2 suite also passed and replayed: 1,735 rank cutoffs, 1,771 coverage cases, 665 near-window pair jumps, 1,372 correction comparisons, and 21 receiver moduli. Neither suite evaluates the main energy from an unfactored input: the energy source is explicitly emulated using the reference factor list. The receiver itself receives no such list. The synthetic exception set checks the numerator and support argument only, not an asymptotic power-saving hypothesis.

## Artifact pins

- `protocol.md`: `203d9284a313f4268417533465c319c2fc152bcb0d5c53541a9c6bb27094fe25`
- `check.py`: `5f878b67b153a4ed4d260347e09d01167471cb4fd4f2c0b07744f3deaf3ad003`
- `results.json` and fresh `replay.json`: `191632945b70975588a43323977c877464f41fa0c45a11287ed45f2189bc2811`
- `final-supplement-protocol.md`: `104fc5a8bc2dae1b0863c25b3411969a2dd532273c0819bd9b4ffa6194352a10`
- `check_final_s.py`: `777b5e614b0707c9b0d581d5fc6f5841f55b5163c7447901fc4c156fae1b6c5a`
- `final-s-results.json` and fresh `final-s-replay.json`: `e2018c5a84d4a0f2594b6abea02bb6f699c5819889e7f6333a893b0873070168`

All evidence uses standard-library Python and exact integer or rational arithmetic. These files and this receipt may accompany the public manuscript. No manuscript or Git state was changed.
