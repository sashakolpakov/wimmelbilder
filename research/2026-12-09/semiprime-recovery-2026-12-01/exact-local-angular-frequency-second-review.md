# Second whole review: exact local-mean frequency sampling

Date: 2026-12-06. Reviewer: `shared_field_retained_measure`.

**Verdict: PASS. No correction to the subject requested.**

## Subject, contribution disclosure, and read scope

I read the ENTIRE subject:

`/Users/sasha/rumor/semiprime-recovery-2026-12-01/exact-local-angular-frequency-power-sampling.md`

9,025 bytes; SHA256 `386ffacb35b2b4043a8c3d8ced58f10d528d247d31ab3389fc757761295ea74b`.

I independently checked its law, arithmetic precision, expected failed/retry work, and stated balanced factor-rate scope. I am the author of the separate completed importance-autocorrelation note `/tmp/local-angular-power-importance-autocorrelation.md`, SHA256 `33bc3880bbc48d7d64ea188d22477b2a9535688453c96d17192d7054dad5833c`. That note used the already acquired spatial-evaluation-label sampler. I did not author this new frequency sampler. The new proof does not need the importance note or the prospective interval-mass construction.

The following completed inputs were previously read ENTIRE in this same working session, and their exact current bytes were rechecked for this review:

- `local-angular-reading-spatial-power-sampler.md`: 13,532 bytes, SHA256 `a2c8368cc0d6e184d2390cdebc65eeca4dd65807b9e748481d709f92377855fb`.
- `primitive-angular-readings-and-the-factor-coefficient.md`: 9,525 bytes, SHA256 `47fe1504ec4a7a26e4957442bc2a98ce06594b3dfc4f7615ebcd883dda84a2c0`.
- `numerator-averaging-of-local-primitive-readings.md`: 9,229 bytes, SHA256 `ebce5a868fa7b21754881446506559deb8023c30f451fd904bff6f70ca636dbc`.
- `joint-angular-and-spatial-fourier-power-sampling.md`: 10,561 bytes, SHA256 `f8341e5372296c9f7677ab53651558b452fee6fa38a544e7c838aa01e1ebb21c`.

These paths are all in `/Users/sasha/rumor/semiprime-recovery-2026-12-01/`. I additionally reread the complete norm-estimate and normalization sections of the spatial-sampler input while checking this transfer. Its established continuous norm theorem is imported here; this receipt does not claim a new independent primary-proof audit of every effective exponential-sum constant in that input.

In the immediately preceding joint-power receiving review I read the complete one-page primary algorithm and proof of Kalai, *Generating Random Factored Numbers, Easily*, at <https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf>. That exact uniform factored-integer theorem is the same import here. Deterministic polynomial-time primality decisions make its implementation exact. No fresh audit of the proof of polynomial-time primality testing or elementary-function bit algorithms is claimed.

## Exact coefficient and acceptance law

The unwrapped geometric probabilities `(1-q_h)q_h^l` sum to one and retain every wrap. The primitive phase therefore has modulus at most one. At `h=1`, every numerator passes and every phase is one, so `B_1=1` exactly.

For `h>1`, insertion of the finite divisor identity into the absolutely convergent geometric series gives exactly

`B_h=(1-q_h) sum_{d|h} mu(d)/(1-q_h^d e(Nd/h))`.

In particular the zero numerator is cancelled by `sum_{d|h} mu(d)=0`. No uniform-residue or independent-phase law is substituted for this actual local numerator law.

Conditional on the geometric interval index `B`, the factored-integer draw is uniform on its interval of exactly `H` integers. Each such integer has raw proposal mass `2^(-B-1)/H`. Multiplying by the stated acceptance probability gives exactly `|b_h|^2/(8H)`. The envelope `A(x)<=2e^{-x}`, `|B_h|<=1`, and `h/H>B` proves acceptance is at most one. Each positive integer belongs to one interval, including exact upper endpoints. Thus the accepted distribution is precisely the infinite positive-frequency power law claimed in the subject.

No finite-grid aliasing is involved: the normalization here is the continuous Parseval sum `Z_infinity`, not the spatial sampler's finite-grid `Z_M`. No conditional zero-angular-mode source is used.

## Precision and all expected work

Every denominator in the divisor formula is separated from zero by `1-e^{-t} >= min(1,t)/2`, with `t=Hd/(Vh)>0`. Hence its inverse is at most `2(1+Vh/H)`. The logarithm of this bound is controlled by the written input lengths. Guard precision for the finite sum is also logarithmic in its divisor count. This justifies `tau(h)` times polynomial written work for a certified absolute evaluation of `B_h`, even if the final sum cancels heavily.

Small exponential values can be enclosed below the required tolerance without a loop proportional to their argument. Reduced rational phases and the additional `2^B` scale require only the stated guard bits. Nested interval comparison with fresh uniform bits has an undecided probability `O(2^{-j})` at stage `j`, conditional on every fixed proposal. Consequently the precision refinements have summable expected cost, including exact zero acceptance probabilities. No zero test is needed.

The proof correctly pays divisor enumeration under the actual proposal law: the mean of `tau(h)` on its interval is at most `(B+1)(1+log((B+1)H))`. Every fixed polynomial in `log h` is bounded by the polynomial at that interval's endpoint. Geometric `B` pays these factors and the precision overhead. Kalai's earlier interval-rejection calls, including every discarded factored integer, are separately paid by their expected count `B+1`.

The input guard gives `E_0 V^3 sqrt(H) <= c_*H/(4V)`. Its continuous norm theorem therefore yields

`3c_*H/(4V) <= Z_infinity <= (5+c_*/4)H/V`.

Acceptance probability is `Z_infinity/(8H)`, and is thus `Theta(1/V)` on this domain. Independent proposal rounds give expected total work equal to unconditional expected proposal work divided by acceptance probability. The proof does not require cost and acceptance within one round to be independent. This verifies the claimed `O(V)` times polynomial written-input cost.

The accepted output length is also controlled. For example, the accepted interval index has tail at most `min(1,C V 2^{-b})`, since the original proposal index is geometric and total acceptance is bounded below by a constant divided by `V`. Its moments are polynomial in `log(2V)`. Together with `h<=(B+1)H` this also verifies polynomial expected written length of the integer and its factor list. The runtime statement remains an expectation, not a fixed coin or runtime cap.

## Actual factor-rate scope

For balanced odd `N=pq`, the prime-row formula follows by deleting exactly the geometric masses at multiples of `p`, while all remaining phases are one. Under the public guard, its numerator stays bounded away from zero and its denominator stays bounded, uniformly in the permitted `V`. Thus `|b_p|` and `|b_q|` are bounded above and below by positive absolute constants.

Conversely the envelope bounds the whole unnormalized mass on multiples of `p` or `q` by an absolute constant. Dividing by `Z_infinity=Theta(H/V)` proves the entire proper-gcd event for an accepted frequency output has probability `Theta(V/H)`. The lower witness is a proper row such as `h=p`; the upper bound may include multiples of `N` harmlessly. This does not assume that only the two prime rows can succeed.

For a selection set with positive probability, multiplying its conditional success by its selection probability gives a subset of this same joint event. At zero selection probability the corresponding joint event is simply zero. The assertion is about mass per original accepted frequency draw; it does not price an independently acquired conditional sampler.

The note expressly leaves other factor exits and decoding of several readings outside this rate assertion. In particular I do not extend it to every possible gcd of a rejected proposal or to arbitrary arithmetic processing of the available factor lists. Nothing in this PASS gives a general factoring lower bound or an expected quarter-exponent factoring algorithm.

This is an ordinary whole-text mathematical receiving review, not formal verification. The subject was not edited. No source/factoring instance, numerical experiment, build, Git operation, or stopped-task output was used.
