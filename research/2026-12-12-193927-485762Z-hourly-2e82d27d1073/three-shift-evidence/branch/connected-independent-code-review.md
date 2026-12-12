# Independent review of the finite-algebra branch controls

I read both Python sources and replayed both preregistered suites using the system Python with `-B`. The SHA-256 digests of the fresh stdout streams match the saved files byte for byte.

| Source | Source SHA-256 | Output SHA-256 |
| --- | --- | --- |
| `check.py` | `5a547095b807b6d1f630aa30722997e1360c001f5dbd427e9c612ee51bf20029` | `8b4fc12c91c8c5d1bed6676e468ad1ad6dbc591507109fc1b3859edf50bfe300` |
| `prime_power_check.py` | `e087e0843ad2fe93cd564c0ebd4554e51db21ab17ece489531a04b9240c25955` | `2b1b2a48dbcae7933524d87917011c4e08dcf29f8671e1a1ae00ebb59dfcff35` |

The public routine takes the blinded multiplication table, identity, tested element, and modulus. Unit-pivot elimination either returns a proper divisor or computes a two-sided matrix reduction. The reported inverse in the full-rank case multiplies back to one. In the intermediate case the kernel and image bases give the two complementary direct factors, and the projected identity acts as identity on the smaller retained factor. Modulo each residue prime the algebra is finite étale, so the kernel and image of multiplication are complementary there. The determinant of this combined basis is therefore a unit when every matrix pivot has cleared.

The first suite exercises 160 mask pairs on two semiprimes, followed by a rank-eight descent. The second exercises 1,024 mask tuples with split factors modulo 121 and 13 and unramified quadratic factors modulo 289. It also checks six interior valuations separately. Native decompositions appear in fixture construction and grading. The executable under test works on the blinded table alone. These controls cover the branching routine. The elliptic generation probability and the coupling to a successful client execution require the separate mathematical proof.
