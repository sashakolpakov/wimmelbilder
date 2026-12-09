# Receiving whole review: exact joint Fourier-power sampling

Date: 2026-12-06. Reviewer: `shared_field_retained_measure`.

**Verdict: PASS, ordinary mathematical receiving review; no correction requested.**

## Exact subject and read scope

I read the entire following subject, including every sampler, expected-cost argument, and factor-ratio/readout section:

- `/Users/sasha/rumor/semiprime-recovery-2026-12-01/joint-angular-and-spatial-fourier-power-sampling.md`
- 10,561 bytes; SHA256 `f8341e5372296c9f7677ab53651558b452fee6fa38a544e7c838aa01e1ebb21c`.

I also freshly read the entire completed input:

- `/Users/sasha/rumor/semiprime-recovery-2026-12-01/primitive-angular-readings-and-the-factor-coefficient.md`
- 9,525 bytes; SHA256 `47fe1504ec4a7a26e4957442bc2a98ce06594b3dfc4f7615ebcd883dda84a2c0`.

For the factored-integer import I read the full one-page primary text, including its algorithm and probability/runtime argument: Adam Kalai, *Generating Random Factored Numbers, Easily*, at <https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf>. The initial oversized tool response was not counted as a read; the subsequent complete 70-line one-page extraction was read. Exact implementation uses a deterministic polynomial-bit primality test inside that generator. This standard replacement ensures exact primality decisions rather than importing a possible Monte Carlo error from a randomized implementation mentioned in the original paper. I have not freshly audited the proof of deterministic polynomial-time primality testing or of general elementary-function bit algorithms.

I did not read the optional nearby-products or asymmetric-neighbor links for this review. The cell integral, normalization, and all probability estimates used here were checked directly. I did not run the proposed sampler, a factoring instance, a numerical experiment, a build, or Git, and did not access stopped work. I did not author or modify the subject.

## Exact joint law

For the primitive row, direct integration over its `h` angular cells gives coefficient

`(W(h/H)/H) exp(-pi i k/h) sinc(k/h) c_h(N-k)`.

Thus its squared modulus is precisely the subject's `w_{h,k}`. Angular Parseval gives row mass `A_h^2 phi(h)/h`; summing the elementary totient expansion on `[H,2H]` gives total mass `T=Theta(H)`. Exponential decay gives the upper bound, and the finitely many small positive integer heights have positive mass. Neither identity assumes access to a Fourier-transform evaluation oracle.

The geometric interval proposal has probability `2^(-B-1)/H` for each integer in its selected interval. Multiplying by the stated acceptance probability gives raw mass `A_h^2 phi(h)/(2 C H h)`. The exponential envelope makes a fixed effectively selectable `C` valid. Hence the accepted row law is exact and its acceptance probability is bounded below by a positive absolute constant.

The prime-power residue probabilities agree exactly with `c_{r^a}(y)^2/(r^a phi(r^a))`: zero has mass `1-1/r`, and each of the `r-1` nonzero multiples of `r^(a-1)` has mass `1/(r(r-1))`. CRT multiplication proves the full residue law. The empty residue at `h=1` is handled correctly.

For each residue, `sum_t sinc^2(t+alpha)=1`. The proposed nonzero shell probabilities are exactly `q_t=2^(-2b-3)`. The envelope `sinc^2(t+alpha)<=8q_t` holds for both centered endpoints and all nonzero integers; `t=0` also satisfies the envelope. Acceptance therefore has probability exactly `1/8`. At `alpha=0`, the deterministic zero lift is correct, including the entire `h=1` case. Multiplying residue and lift laws gives exactly the conditional distribution obtained from `w_{h,k}`.

## Full expected bit invoice

Kalai's exact uniform factored draw up to `(B+1)H`, followed by interval rejection, takes `B+1` calls in expectation for the supplied `B`. The numerical `B` has a geometric distribution. Each call has polynomial expected work in its input bit length; the factor list supplies the totient and all CRT data. At cutoff one, returning the factored integer one directly covers the elementary endpoint.

The row and lift rejection costs include failures. The renewal identity for independent attempts uses their unconditional expected work divided by their acceptance probability; it does not assume that work and success within an attempt are independent. The constant row acceptance and the lift acceptance `1/8`, together with all finite polynomial moments of the proposal variables, give the stated expected polynomial-bit bound.

The exact-real comparison argument is also sufficient. Conditional on a fixed proposal, independent uniform bits remain unresolved at enclosure precision `j` with probability `O(2^-j)`. Polynomial work per precision stage is consequently summable. The rescalings cost polynomially many guard bits in `B,b`; exponentials with large negative arguments can be bounded above by the requested absolute tolerance without expanding their numerical magnitude. Sine uses the rational fractional phase. Probabilities zero or one cause no positive-probability nontermination. The output length of the signed lift is included through the geometric proposal for `b`; the proof does not assume finite expected numerical `|k|`.

No rejection stage requires enumerating a numerical interval of length `H`, factoring a uniformly chosen unfactored integer, or computing the unknown normalizer `T`.

## Selection, conditioning, and tails

I checked the balanced claims by separating `gcd(h,N)=1,p,q,N`. At zero angular frequency, the single row `h=p` has constant unnormalized power, while the two improper spatial gcds have total power `O(1/H)`. Therefore the zero-mode event has probability `Theta(1/H)` and its conditional spatial success is `1-O(1/H)`. This conditioning does not become a free conditional sampler.

For each nonzero signed `k` with `|k|<=p/2`, the proper-spatial-gcd power is `Theta(H^-2)`: the upper bound uses `|c_{rj}(N-k)|<=j`, and the lower bound uses `h=p`. Summing the `2K` labels and dividing by `T` gives the stated probability per original draw. Accepting all angular labels gives balanced spatial success `Theta(1/H)` from the row marginal; discarding labels cannot increase that success probability per original draw, although conditioning can change the success fraction among retained draws.

For arbitrary prime ratio and every integer height, summing the row envelope over multiples of `p` or `q` gives `O(1/p)` after normalization. The bound remains valid for fresh draws after adaptive height selection. At a dyadic height with `H<=p<2H`, `(p,0)` supplies the stated matching lower bound and the improper zero-mode mass is `O(1/p)` relative to that witness.

For the angular gcd, grouping by `a=gcd(h,|N-k|)` gives

`Z_k <= C tau(|N-k|) min(1,H^2/k^2)` for `k!=0,N`.

Both versions follow from the two displayed uniform weighted-sum bounds in the subject. Summing the minimum over nonzero multiples of a prime costs `O(H/r)`, also when `r>H`. The elementary uniform divisor bound applies up to `|k|<=N^4`. The centered sinc tail gives `Pr(|k|>X | h)<=C min(1,h/X)`; the row law has `E h=O(H)`. Thus the entire omitted tail is `O(N^-2)` for `H<=N^2`, as required. The exceptional labels `0,N` are correctly excluded from the proper angular-gcd event.

The explicit balanced odd-prime example `k=p`, `h=2(q-1)` has unit spatial gcd and Ramanujan value `-2 phi(q-1)`. Its stated lower bound follows, for example, from the elementary inequality `phi(m)/m>=1/(1+log_2 m)`. This example and the two-label upper bound establish the claimed `N^(-1/2+o(1))` angular-only scale in that regime.

## Scope

The result is an actual exact classical joint-label sampler with expected polynomial bit cost, not merely an existence or moment identity. The probability and repeat-count statements concern the particular spatial/angular gcd readouts and the explicitly stated ranges. They do not exclude joint decoding of several samples, furnish an efficient zero-mode conditional draw, prove a general factoring lower bound, or establish an `L_N[1/4,O(1)]` factoring algorithm. No broader claim is needed for this PASS.

Both local subject/input hashes above were rechecked immediately before this receipt was created. This is an ordinary whole-text mathematical review, not a formal verification or a fresh audit of every primary analytic import in the older primitive-reading note.
