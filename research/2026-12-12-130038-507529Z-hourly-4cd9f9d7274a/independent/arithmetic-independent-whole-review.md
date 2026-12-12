# Independent whole-proof and exact finite review

Reviewed 2026-12-12 by arithmetic_support_structure. Public-clear receipt.

**PASS.** Whole-read source: `one-bit-quadratic-readings-for-narrow-divisor-intervals.md`, 10,976 bytes, 79 lines, SHA-256 `acac3d78a1b74d4d2d7b6856a92db073aa1ba9e0f54b4b2ee1558d49d093cdb6`. No mathematical correction is requested for these bytes.

The exact factor-pair encoding is valid for integer endpoints, including native squares, singleton intervals, and endpoints 1 and v. The lower prime window and upper cutoff window imply t²≥vrs. On every native integer x, the polynomial perturbation is bounded by 3/(100v⁴), less than the v⁻² sign margin. The two auxiliary primes are distinct and exceed v; the cutoff forbids placing both on the same operand. This establishes the entire divisor count, not merely one implication. The first-alias mean identity is used only when t²<2vrs.

The shell estimate and constant 104 are valid for the stated E. Heath-Brown's short-interval prime theorem at exponent 2/3, tiled across the supplied prime window, gives the uniform prime density needed for sequential rejection. Output pairs have at most two ordered prime preimages and atom bound O(log²(vY)/(YH²)). The printed exceptional-pair bound follows, uniformly over adaptively requested native intervals when every repetition draws a fresh ticket. The bit supplier remains a hypothesis; its time cap includes bad pairs.

The known-divisor deletion also checks. The native interval and its reciprocal have logarithmic length O(2⁻ᵏ). Only a bounded number of powers-of-3 layers intersect either interval. Within each layer, the ideal binary subset logarithms have spacing 2⁻ᵏ log 4, and the stated prime perturbations preserve spacing at least 2⁻ᵏ(log 4−1/32). Thus only a bounded number of pad divisors must be listed. Among genuine divisors of v=nκ, coprimality of n and κ identifies gcd 1 exactly with pad divisors, and gcd n exactly with complements of pad divisors. Deleting those words leaves boundedly many integer gaps and preserves a factor-revealing divisor. All subintervals remain in the same permitted narrow class. Decision bisection, verification, capping, and restart therefore give the stated conditional factorization implication.

## Independently preregistered finite checks

The protocol was saved before the first checker run. It uses exact integers/Fractions and deterministic primality testing restricted to integers below 2⁶⁴. It contains no scalar-acquisition oracle or performance experiment.

- 3,160 native intervals and 6,320 finite prime windows; no prime window was empty.
- 37,920 encoded tickets agreed with independent enumeration of the factor pairs of vrs. This includes 10,560 singleton tickets, 22,368 empty-native tickets and 3,720 tickets touching an endpoint.
- 198,612 native-word sign checks passed. Of the encoded tickets, 34,104 were in the first-alias range; the remaining broad-window controls test only the unconditional count encoding.
- Seven structured k=3 pad fixtures, including repeated prime powers, passed exact reciprocal rounding, deletion and preservation of revealing divisors. All seven decision-only bisections returned verified proper divisors, using 1,186 logical queries in total. The largest native padded integer had 350 bits.

These finite controls deliberately use Y=2⁵⁵ rather than the theorem's v-dependent exponent. The k=3 pad satisfies the certified ratio and separation properties, but is larger than the theorem's M≤n^(1/4) allowance for these small native inputs. Thus the tests validate finite algebra and the receiver structure, not literal asymptotic setup, short-interval prime density, the error-budget hypothesis, or a new factoring algorithm. Known finite factors are used only to emulate and independently verify the requested counts.

A fresh standard-library replay `python3 -B check.py > replay.json` was byte-identical to `results.json`.

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| protocol.md | 2326 | 33efd21ffbf321d7ec69688bd8729e0d69bc6f21896cd11d2a18a6cf6366cfdb |
| check.py | 7026 | c10a986ae3f045867093925844dbf98875958ff810f98b47793a1010ee81c882 |
| results.json | 3275 | 95642494404babd8c10c746fcec5f3148ba3ff1d324e3813e6f7ec7c9bb1a8fc |
| replay.json | 3275 | 95642494404babd8c10c746fcec5f3148ba3ff1d324e3813e6f7ec7c9bb1a8fc |

No workspace manuscript or Git state was changed by this review.

## Final revision binding

The final source changes the staging sentence to “Use fresh random coins at each of the following stages.” This correctly avoids claiming unconditional independence of the r-dependent second and third ranges. The proof is unchanged from the previously reviewed 9,609-byte version `4156f0ef…`.

The two added finite paragraphs agree with the author’s `results.json` and `rank-results.json` under `/tmp/20261212-one-bit-divisor-intervals`: 6,175 intervals, 18,525 tickets, 4,997 empty intervals, 90 multiple-divisor intervals, 34 Fourier controls with maximum reported discrepancy 7.105×10⁻¹⁵, and five clients with 40 total queries. The k=20 rank control reports 36,689,674,240 pad divisors, six tested mask occurrences, six holes and a 110,911-bit padded native modulus. I inspected these JSON results to bind the added text; the independent replay performed for this receipt is the separate exact suite listed above. The conductor independently replays the author’s two programs.
