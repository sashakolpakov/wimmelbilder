# ARSE-100 square-target field/ideal benchmark

This directory records a local benchmark of the exact two-point
square-target field construction and the ideal-square certificate from
[the two-point sampler](../../notes/planted-two-smooth-values.md) and
[the square-cofactor ideal note](../../notes/planted-square-cofactor-ideals.md).

The benchmark input is ARSE-100, which is RSA-100, a 330-bit modulus:

```text
N = 1522605027922533360535618378132637429718068114961380688657908494580122963258952897654000350692006139
```

The run uses degree $d=3$ and the padded coefficient algorithm with
the actual guards

```text
W >= 2 M_w,   H >= 22528(beta+1),
|f_i| + 4 W |A_i| <= H |G_i| b_i^n / 2048,
```

and the target bound `|v_i| <= H |G_i| b_i^n / 2048`.  It does not
factor the discriminant or the square cofactor.  Every accepted trial
is checked for:

- `F(P_i) = v_i = ell * h_i^2`;
- `F(r,Q) = N(1+2w)`;
- irreducibility modulo 2 (hence primitivity and irreducibility over Q);
- the simple-root and admission gates (`ell` not dividing `A b_i h_i`);
- the exact index identities for `I_i = (A z_i)` and the prime ideal
  `p = (ell, beta - t)`;
- the ideal certificate `I_i^circ = p (J_i^circ)^2` after saturation by
  `T_0`, with all saturation indices coprime to `T_0`.

## Files

- `square_target_core.py`: core exact arithmetic, lattice solution,
  two-point construction, ideal HNF/SNF and saturation routines.
- `bench_sampler.py`: fixed-point/fixed-environment padded sampler with
  rejection and full certificate verification.
- `results.json`: compact record of the 20-field run.

## Historical invocation

The saved run used this command in its original working directory:

```sh
python3 bench_sampler.py
```

This command overwrites `results.json` in its working directory. Preserve
the retained record; any reproduction belongs in a disposable copy.

The run is deterministic in its seeds.  It uses local SymPy HNF/SNF;
no remote host was used.

## Results

The saved record reports 20 accepted fields and 22 attempts, an
average of 1.1 attempts per field (maximum 2). Each field has two
point records and two successful certificate flags. The mean recorded
loop time was 0.03574 s (range 0.0312--0.0422 s). The timer starts
after `setup` and includes attempted draws and certificate computation;
it excludes setup, imports and final serialization. Across the run,
`ell` ranged from 11 to 7013,
`delta` from 1 to 219, `H` had 237--246 bits, `F` coefficients had
347--356 bits, `disc(F)` had 1364--1414 bits, and `T_0` had
1709--1768 bits. Every field records successful index, certificate and
coprimality flags. These are archived program reports, not an
independent arithmetic grade.

| seed | att | time (s) | ell | delta | H bits | F bits | disc bits | T0 bits | cert | sat indices |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|:---|
| 0 | 1 | 0.037 | 3307 | 3 | 244 | 354 | 1408 | 1761 | ok | [3307, 162043, 1, 7] |
| 1 | 1 | 0.032 | 79 | 1 | 244 | 353 | 1400 | 1752 | ok | [79, 711, 1, 3] |
| 2 | 1 | 0.042 | 1277 | 1 | 244 | 355 | 1405 | 1759 | ok | [1277, 31925, 1, 5] |
| 3 | 2 | 0.040 | 173 | 11 | 245 | 355 | 1408 | 1763 | ok | [4325, 173, 5, 1] |
| 4 | 1 | 0.034 | 59 | 7 | 241 | 349 | 1380 | 1728 | ok | [59, 59, 1, 1] |
| 5 | 1 | 0.031 | 113 | 219 | 246 | 356 | 1414 | 1768 | ok | [113, 113, 1, 1] |
| 6 | 1 | 0.034 | 173 | 9 | 238 | 347 | 1366 | 1711 | ok | [173, 173, 1, 1] |
| 7 | 1 | 0.037 | 569 | 3 | 240 | 349 | 1385 | 1734 | ok | [569, 68849, 1, 11] |
| 8 | 1 | 0.035 | 11 | 135 | 245 | 355 | 1410 | 1763 | ok | [11, 11, 1, 1] |
| 9 | 2 | 0.033 | 1229 | 3 | 241 | 352 | 1383 | 1733 | ok | [1229, 1229, 1, 1] |
| 10 | 1 | 0.037 | 157 | 23 | 243 | 352 | 1392 | 1742 | ok | [18997, 157, 11, 1] |
| 11 | 1 | 0.036 | 7013 | 1 | 246 | 355 | 1406 | 1760 | ok | [343637, 7013, 7, 1] |
| 12 | 1 | 0.037 | 571 | 1 | 238 | 349 | 1371 | 1719 | ok | [571, 27979, 1, 7] |
| 13 | 1 | 0.034 | 43 | 11 | 240 | 349 | 1378 | 1726 | ok | [43, 43, 1, 1] |
| 14 | 1 | 0.034 | 443 | 11 | 245 | 356 | 1410 | 1766 | ok | [443, 443, 1, 1] |
| 15 | 1 | 0.032 | 47 | 9 | 240 | 351 | 1383 | 1732 | ok | [47, 47, 1, 1] |
| 16 | 1 | 0.039 | 4357 | 1 | 242 | 350 | 1388 | 1736 | ok | [352917, 4357, 9, 1] |
| 17 | 1 | 0.038 | 331 | 19 | 243 | 352 | 1392 | 1743 | ok | [331, 8275, 1, 5] |
| 18 | 1 | 0.039 | 1889 | 1 | 237 | 347 | 1364 | 1709 | ok | [47225, 92561, 5, 7] |
| 19 | 1 | 0.034 | 113 | 11 | 239 | 347 | 1371 | 1717 | ok | [113, 5537, 1, 7] |

The saturation indices retain primes dividing the chosen `h_i` that do
not divide `T_0`; this is consistent with the certificate, since those
factors appear on both sides as the square `(J_i^circ)^2` or the prime
`p`.  For example, in seed 18, `I_1^circ` has index `1889*5^2` and
`J_1^circ` has index `5`, while `I_2^circ` has index `1889*7^2` and
`J_2^circ` has index `7`.

## Scope and caveats

This is a benchmark of the algebraic field/ideal-square pipeline and
the exact two-point coefficient construction at 330 bits.  It is not a
complete factoring run: it records a pair of square-target evaluations
and two certificate flags per field. The two-point theorem supplies
one ratio per field; this run does not collect a squareclass dependence,
find a factor, or test the global relation stage.

The exact asymptotic degree-flexible source guards fail at 330 bits
(`e_0 = floor((n-5)/(9008*d))-1 = -1` for `d=3`), so this run uses
custom parameters intended to satisfy the explicit finite guards of the
two-point and padded-coefficient lemmas.  The reported timings are
local SymPy loop timings, not full setup or process costs.

## Read-only record audit

`audit-records.py` reads the compact JSON and inspects the source's
syntax tree without importing or executing either sampler module.
It binds their current bytes, verifies the 20-record schema and
reported aggregates, and checks where the recorded timer starts.
Run `python3 -B audit-records.py` to regenerate `audit-records.json`.

The record does not retain `F` or the ideal matrices, so it does not
contain enough evidence to replay the reported ideal certificates.
The cofactors `h1` and `h2` are recoverable as `delta*z1` and
`delta*z2` from saved fields, although omitted as named fields.
Current source hashes are audit-time commitments; there
is no pre-run source commitment in `results.json`. The successful rows
also omit rejection reasons and setup time. The observed 20/20 fields
and 22 attempts do not establish an ordinary-draw probability law.

The audit separately checks the small cubic normalization
counterexample documented in
[the research note](../../notes/quarter-sixth-path-audit.md).
It makes no new benchmark draws and performs no factor search.
