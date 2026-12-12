# Independent compact-front proof and finite-control receipt

Date: 2026-12-12. Public-clear. This receipt concerns the explicitly registered controls and the stated dynamic-front argument; it is not a binding to a later manuscript revision.

## Mathematical scope

For A=9867 and the fixed base D0, the old divisor cover on [A,D/A] and its r-multiple overlap whenever r<=D/A^2. The proposed stronger bound r<=D/(2A^2) therefore preserves the 26/25 mesh on [A,Dr/A]. The update uses distinct primes and checks native gcds before adjoining them.

For an uncapped step, the floor bounds give r>=D/(5A^2) since D0>10A^2. Hence D_new>=D_old^2/(5A^2), and log(D/(5A^2)) at least doubles. There can be O(log log n) such steps before the cap; consequently the number of supplied divisors is O(log n), including the fixed initial 2048 and the final independent prime ell. A capped step has D_new>=(floor(n^(2/3))-D_old)/2, which exceeds n^(2/3)/3 and A sqrt(n) for all sufficiently large n. The finite initial range must be separated, as the protocol does. The narrow variant replaces the cap by n^(2/5) and target by A*n^(1/3); its capped termination follows for sufficiently large n from n^(1/15)>3A, with floor guards. These arguments concern ordinary known-factor generation, not acquisition of an earliest cutoff.

## Frozen wide-front controls

The protocol preceded implementation and execution. The first run passed without fixture changes or amendments; its replay is byte-identical. Seven declared native inputs include balanced and unbalanced distinct-prime products, a prime cube, a square times a distinct prime, and two prime squares. Every fixture completed its front. They contain 20 uncapped and four capped steps. All 298,768 adjacent mesh tests passed. Independent known-factor enumeration examined 851,968 unordered factor pairs and agreed with the d=u*v reconstruction. All seven positive-shell cutoffs had square discriminants and proper native gcds. Both signs of the declared r/8 coarse perturbation recovered the integer cutoff in all 14 cases.

Separate scripted controls forced one duplicate-prime rejection, one composite rejection, then a fresh accepted prime. Another test forced a proper native gcd and verified the factor exit without appending that prime. The declared small input used the direct-handling marker. All squarefreeness and repeated-power distinctions passed.

The coarse readings are supplied by the known-factor emulator. The scripts do not compute the unknown cutoff efficiently, establish the exceptional-modulus hypothesis, or claim a numerical factoring improvement. FLINT primality is used for exact validation; no asymptotic runtime claim is inferred from that implementation.

## Separate narrow-front control

A second protocol was frozen after the wide suite passed and without changing any wide file. On the declared three-prime, 385-bit native input, the narrow construction made a 154-bit D and a squarefree k with 65,536 divisors. All 59,364 mesh-gap checks passed. Of 150 near-square pairs, 69 had u<=D and 81 had u>=ell. Every associated smaller native operand b satisfied the exact inequality b^5<=3^5*n^2. The true first cutoff was positive in the declared shell and yielded a proper gcd. The narrow replay is byte-identical. This tests the representation dichotomy and bound; it does not implement the small-root recovery or numerically test the asymptotic bad-mass estimate.

## File inventory

The programs run from this directory using `$HOME/.venvs/global/bin/python3 -B check.py` and the analogous `narrow_check.py`. Original results are retained separately from replay files.

| File | Bytes | SHA-256 |
|---|---:|---|
| `protocol.md` | 5154 | `592359f940db1b84e46a91a82645e9c7491373ad73dc306552a47f68ee01c830` |
| `check.py` | 11350 | `1a5b5601eb2505af2a71959c9dfc6efc4304cb508e1b02d0e0c0b9a2afaf399d` |
| `results.json` | 21937 | `7a48656bbdf081f9a6ab950bb625ec1fb2c5cadf4dc77875361707f9e27f0e60` |
| `replay.json` | 21937 | `7a48656bbdf081f9a6ab950bb625ec1fb2c5cadf4dc77875361707f9e27f0e60` |
| `narrow-protocol.md` | 1641 | `c40fbed5efa72f54fc585a40b141f8a40ff8df3a295a25e9716265e73da45e70` |
| `narrow_check.py` | 3397 | `0d9cdd6951013c67383190adc0b2c259b23fe8e68aa371908390293972a8c4d8` |
| `narrow-results.json` | 2412 | `39d56e0a2b00e3c33ab5b23b147763de72b5c66206ddd456c35e8bd66f9719e2` |
| `narrow-replay.json` | 2412 | `39d56e0a2b00e3c33ab5b23b147763de72b5c66206ddd456c35e8bd66f9719e2` |

No archive manuscript or Git state was edited by this suite.
