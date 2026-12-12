# Independent review of the short difference stencil

Reviewed the whole 13,214-byte paper `short-difference-stencils-and-a-marked-cyclic-coefficient.md`, SHA-256 `528734341c7d1c252d8e6dce0ad07a6be3c197f6580e8d39f102f46c6f6157e2`. The rank-`d` elimination, one-extra-digit cancellation, rational Taylor computation and local zero-count statements pass.

For every native prime r, the d/φ(r^i) valuations at r-power roots strictly precede v_r(n); all other roots away from 1 are units. This gives the full native valuation (d+1)v_r(n) of the denominator and validates the common precision for the two determinants. The weighted coordinate is integral from its rationality and the strict bound above −1 after dropping the trivial root. The determinant formula uses the first column and H evaluated at X=0. For the direct quotient, r−1>d pays every denominator k after reduction by t^d=n. At the reduced constant all k>1 have a strict spare valuation. Consequently the normalized geometric sum is invertible with the stated finite series, and the extra digit suffices for both explicit coefficient divisions by n. Conversion back at t=−1 retains the requested coordinate.

The Taylor tail has the required strict bound for the marked case already at its first omitted term. The short-width zero estimate distinguishes the Sidon argument at d=1 from the fixed-d rational-curve argument. The pole at zero and its value at infinity rule out all monomials on the stated good primes; the finite exceptional primes for varying d remain outside the asserted uniformity.

Independent direct runs with the global FLINT Python regenerated all three saved output streams.

| Command | Output SHA-256 |
|---|---|
| `python3 -B check.py` | `b6966b3d6f8d184bb31ff826127cdb515df19ebdbe3ae67caae9db749e0fe24d` |
| `python3 -B sign_check.py` | `21c59118a2b8ae780f95f88b675333417a57f007558b692bebd14a7e175f705e` |
| `python3 -B normalized_check.py` | `e0b32ea8545c7d2bcce7ef58c87060052f4480755df75b16701602a9d6ef37e1` |

The small exact systems and the fixed 239-bit grading fixture exercise the written family and its two precision routes. The sparse-zero theorem supplies the population bound.
