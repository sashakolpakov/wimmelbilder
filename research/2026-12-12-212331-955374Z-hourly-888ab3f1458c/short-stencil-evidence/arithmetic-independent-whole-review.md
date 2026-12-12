# Independent arithmetic review

Reviewed the complete final workspace source `short-difference-stencils-and-a-marked-cyclic-coefficient.md`, 13,214 bytes, SHA-256 `528734341c7d1c252d8e6dce0ad07a6be3c197f6580e8d39f102f46c6f6157e2`.

Result: PASS. No mathematical correction requested.

The native resultant valuation is exactly v_r(n)(d+1) under r>d+1, including repeated prime powers. The Fourier integrality argument is valid because every nonidentity summand has valuation greater than -1 and the resulting sum is rational. This supports the Cramer numerator cancellation and the precision n^(B+d+1). The marked polynomial, reversed indices, and conversion from H(0) to the requested cyclic coefficient agree with the defining system.

I independently derived the small-algebra cancellation used in the added one-extra-digit section. In t^d=n, the reduction of each binomial term cancels its native denominator. The constant term of U is a unit at every native prime. Dividing W by n at precision n^(B+1), retaining the v_0/n carry when dividing the mark by t, and using the nilpotence t^(dB)=0 therefore produce the claimed exact output modulo n^B. The implementation evaluates the resulting polynomial at t=-1, which is the original X=0 coordinate; it does not confuse the two constant coefficients.

The stronger Taylor guard and tail precision are sufficient. The d=1 ordered-ratio argument gives s(s-1)<=r-2. For fixed d, the rational function R_d has a simple pole at zero and cannot be a monomial; the divisor-stabilizer and ordered-pair argument give the stated O(d+sqrt(dr)) count on the explicitly qualified good primes. The manuscript does not claim a uniform characteristic-independent constant for varying d. Its numerical-degree cost and lack of a large-order factorization contractor are clearly stated.

All three production/reference scripts were whole-read. Fresh runs with `/Users/sasha/.venvs/global/bin/python3 -B` reproduced each stored JSON byte for byte:

- `check.py`: `b6966b3d6f8d184bb31ff826127cdb515df19ebdbe3ae67caae9db749e0fe24d`.
- `normalized_check.py`: `e0b32ea8545c7d2bcce7ef58c87060052f4480755df75b16701602a9d6ef37e1`.
- `sign_check.py`: `21c59118a2b8ae780f95f88b675333417a57f007558b692bebd14a7e175f705e`.

The reported 360/7,122 determinant comparisons, 160/3,880 Taylor comparisons, 420 Sidon tests, 1,940 small sign trials, 960 mixed targets and 310 proper gcds (154 on mixed targets) match the outputs. The 32 marked 239-bit outputs and 40 extra individual positions agree between the applicable algorithms. All 32 large marked gcds are one; eight have a mixed native sign target. These are finite fixed-address controls, not a population estimate or evidence of native factor acquisition. Known factors are used for grading, not supplied to the production contractions. The registered normalized and sign protocols match their actual loops.

The linked special-resultant reference was opened and its norm/resultant context checked; the proof here supplies the particular quotient-ring construction directly. This receipt and the existing evidence files are public-clear for the authorized checkpoint.

Reviewed by the arithmetic-support agent, 12 December 2026.
