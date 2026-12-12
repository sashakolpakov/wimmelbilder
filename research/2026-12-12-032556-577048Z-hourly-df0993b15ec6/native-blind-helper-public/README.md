# Native-blind helper-bank experiments

This packet contains two separately predeclared finite experiments, their untouched original records, a fixed-input correction replay, and a portable reproduction wrapper. All files were authored within this project. They contain no collaborator-private fixtures, imported private code, or agent reasoning traces.

The mathematical question is whether publicly generated, fully factored helper coefficients can supply useful conic points for an unknown odd composite input. The generator receives only the plain integer `N`, a public unit square `c`, its declared tag, and its own random generator. A separate seeded routine draws a unit `t`, supplies `c=t*t mod N`, records a commitment, and discards `t`. The coefficient generator never reads `t` or the private random generator. Seeds are public for reproducibility, so this is an audited separation of code inputs, not a cryptographic hiding claim.

## Protocols and outcomes

The initial tagged protocol has eight inputs, one row each, and tag `T=17`. Its helper primes are all `1 mod 8`. It generates `A=B=c mod N`, with the additional specified splitting conditions, and asks PARI for the first point on `A*x^2+B*y^2=z^2`. The second protocol has four inputs, one row each, and no extra tag (`tau=1`). Its helper primes are `3 mod 8`, with asymmetric helper Legendre conditions; its regular conic is `A*x^2-B*y^2=z^2`. Both helpers `A` and `B` are products of exactly two distinct primes. Every helper prime is independently checked with PARI `isprime`.

All attempted rows are retained. No helper-bank generation failed or reached a cap. The following entries give gcds of the three primitive regular coordinates with `N`. A gcd equal to `N` is not a proper factor.

| Bank | N | c | A bits | B bits | Regular coordinate gcds |
|---|---:|---:|---:|---:|---|
| Tagged | 77 | 67 | 29 | 92 | 11, 1, 1 |
| Tagged | 143 | 53 | 33 | 99 | 1, 1, 1 |
| Tagged | 225 | 76 | 32 | 100 | 1, 225, 1 |
| Tagged | 899 | 226 | 40 | 122 | 1, 1, 1 |
| Tagged | 1155 | 676 | 40 | 121 | 5, 3, 1 |
| Tagged | 1763 | 264 | 40 | 121 | 1, 1, 1 |
| Tagged | 4087 | 766 | 46 | 138 | 1, 1, 1 |
| Tagged | 21353 | 10227 | 48 | 148 | 1, 1, 1 |
| Tag-free | 143 | 100 | 24 | 74 | 1, 1, 1 |
| Tag-free | 225 | 64 | 25 | 76 | 1, 9, 5 |
| Tag-free | 1155 | 1024 | 30 | 88 | 5, 3, 1 |
| Tag-free | 21353 | 15478 | 40 | 124 | 1, 1, 1 |

Thus the tagged regular conics have 2 proper-factor rows out of 8, and the tag-free regular conics have 2 out of 4. These are selected fixed small inputs and one deterministic solver output per generated conic. No population success estimate is inferred.

## Retained initial failure and exact signed verification

Both protocols also test the signed equation `A*u^2-B*v^2=C*w^2`, where `C=17*N` for the tagged bank and `C=N` for the tag-free bank. This test does not invoke `qfsolve` on a form containing `N`. It constructs a certificate lattice from the known helper primes and the public line `u=v mod N`, then applies positive-definite lattice reduction and shortest-vector enumeration. Every resulting identity is checked over the integers.

The initial tagged implementation serialized PARI `qfminim`'s real approximation to the minimum norm. Its exact-integer equality assertion failed on all eight rows. Those original error records and the original script remain untouched. The corrected engine instead prints the exact integer quadratic norm of the same lattice vector. The sole arithmetic-output edit is from `z[2]` to `v~*matdiagonal([A,B,C])*v`. The signed verification script reuses the original eight public squares and helper pairs; it performs no resampling.

All eight tagged signed identities pass after this correction. Their outcomes are:

| N | Primitive signed coordinate gcds | Raw content gcd with N | Native u/v |
|---:|---|---:|---:|
| 77 | 1, 1, 11 | 1 | 1 |
| 143 | 1, 1, 1 | 1 | 1 |
| 225 | 1, 1, 1 | 1 | 1 |
| 899 | 1, 1, 1 | 1 | 1 |
| 1155 | 1, 1, 1 | 7 | 496 |
| 1763 | 1, 1, 41 | 1 | 1 |
| 4087 | 1, 1, 1 | 1 | 1 |
| 21353 | 1, 1, 1 | 1 | 1 |

At `N=1155`, the raw vector is `(22506765333183581086,10657591,-75463629103194161644871)` and has content `7`. Its raw first two coordinates agree modulo `N`. After cancellation the ratio is `496`, and `gcd(496-1,1155)=165`. The content had already exposed the factor `7`. This illustrates why primitive cancellation must check native content before claiming preservation of a prescribed root. At `N=1763` the content is `17`, which is a native unit.

All four tag-free signed identities pass. Their primitive coordinate gcds and raw content gcds are all `1`, and each primitive ratio is exactly `1`. There are no signed proper-factor or mixed-ratio hits in that bank.

## Reproduction and provenance

Use Python 3 and PARI/GP available as `gp` on `PATH`. The recorded environment was PARI/GP 2.17.4, arm64 macOS. Run from this packet directory:

```sh
python3 replay_native_blind_helpers.py --run-dir /path/to/a/new/replay-directory
```

The destination must not exist. The wrapper preserves all packet files. In the new directory it changes only the engines' literal `/tmp` output location to the directory containing each script. It first reproduces the original tagged run, including the failed assertions, then replaces that temporary engine with the corrected version and replays the fixed signed inputs, then runs the independent tag-free protocol. It compares all generated helpers, raw and primitive points, errors, and gcds against the originals. Timestamps, run durations, script hashes after the portability edit, and traceback pathnames are excluded from that arithmetic comparison. An exact rerun on the recorded platform passed all three comparisons; its report is included as `portable-replay-verification.json`.

The original elapsed times were 3.55 seconds for the tagged run, 1.17 seconds for its signed correction replay, and 1.58 seconds for the tag-free run. The complete portable reproduction took about 8.5 seconds. Durations are observations on this machine, not complexity bounds. A different PARI version can choose a different valid first seed or a tied shortest vector; the full output remains available if an exact-output comparison then fails.

The coefficient fixture is extracted from the two frozen result files, with all twelve rows. `MANIFEST.json` records every public file's SHA-256. The wrapper has no private input-file dependency. The original engines use only the supplied helper-prime lists for `qfsolve`; no native factorization is requested. Integer identities, integer content, and all reported gcds were also recomputed independently in a separate Python check before this handoff.

The tag-free protocol imposed the stated Jacobi/splitting conditions but did not impose that every helper have one common Legendre profile at every prime dividing `N`. A proposed common-profile experiment was not run, and is not included in these counts.

## Complexity limits

The finite generator searches literal arithmetic progressions, with fixed recorded caps, and uses `isprime` on each candidate. The results verify the selected outputs; they do not give a quarter-scale bound on finding such primes for arbitrary inputs. The helper bit lengths alone do not price that search. Likewise, the small observed hit counts do not establish a lower bound on factor-producing seed probability. The unresolved target remains an all-input classical algorithm at `L_N[1/4,O(1)]` cost.
