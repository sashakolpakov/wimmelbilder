# Reusable all-sheet norm-conic solver

`all_sheet_norm_solver.py` is a standalone Python 3 implementation using only the standard library. It lists the primitive triples

    a² − kappa*N*b² = C*d²,  1 ≤ d ≤ D,

for the supplied auxiliary roots `v² = kappa*N (mod C)`, retaining both signs of `(a,b)` and choosing `d>0`. The native modulus `N` is odd and nonsquare. The caller supplies the promise that `C` is odd, positive, squarefree and coprime to `N`; the program does not factor `C` to verify squarefreeness. It validates every supplied root. A single root searches that auxiliary component on every native sheet. Supplying all roots searches all auxiliary components.

For the real case `kappa=1`, `B` means the explicit bounds `|a|,|b| <= 2**B`. Its **numerical value**, not merely its binary length, is charged to the algorithm. The implementation uses rational approximations to the two real embeddings, dyadic boxes, exact rational Gauss reduction and integer interval endpoints. Final equation and height tests are exact. The imaginary case uses the definite metric directly. Central-line multiples are skipped and repeated points from overlapping boxes are removed.

Examples:

```sh
python3 all_sheet_norm_solver.py 15 1 --kappa 1 --D 3 --B 5
python3 all_sheet_norm_solver.py 15 1 --kappa -1 --D 3
python3 all_sheet_norm_solver.py N C --kappa 1 --v V1 --v V2 --D D --B B
```

For `C=1` the auxiliary root defaults to zero. Otherwise use repeated `--v` options or `--roots v1,v2,...`. `--max-candidates M` is an optional explicit work cap. Exceeding it raises an error and returns no purported complete list. The reusable function is `list_points(N, C, kappa, roots, D, B=None, max_candidates=None)`.

## Reproducing the checks

Place the following files together, then run:

```sh
python3 verify_all_sheet_norm_solver.py > reproduced-small-panel.json
python3 verify_all_sheet_norm_solver_real_rectangle.py > reproduced-real-result.json
```

The fixed protocol was saved before computation in `all_sheet_solver_verification_protocol_20261212.json`. The small panel covers 360 parameter cases and 1032 solver calls. All outputs match direct enumeration, including all auxiliary roots together, each root separately, repeated input roots, both coordinate signs, denominator endpoints and explicit height caps. Sixty-six real cases have nonempty outputs; the same 66 exercise removal of points repeated across boxes. Four hexagonal-metric disks test exact half-integer Gauss ties and boundary inclusion. The complete case records are in `all_sheet_norm_solver_small_panel.json`.

The separate real fixture is the first common-positive-color rectangle in a previously published fixed census, with `N=4087`. The original rectangle already had an ordinary coordinate factor; this is an implementation check, not a new factor-discovery experiment. Its independently written compact fixture is `all_sheet_norm_solver_real_fixture.json`, so the replay requires no original `/tmp` file. The frozen choice `D=7, B=28` has `2**(2*B)<C`; therefore the correct result is empty. The solver completed 352 metric disks and 3480 candidate tests, and the independent inequality verifies emptiness. We did not tune this cap after seeing the result. Nonempty real behavior is covered by the exhaustive small panel.

The saved JSON outputs include elapsed time, which changes on replay. Compare their parameter sets, point lists, deterministic statistics, error lists and protocol/source hashes rather than requiring timing-byte equality. A final metadata-only change clarified auxiliary-root coverage and made the CLI reject an omitted root list for `C>1`; the entire fixed panel was rerun afterward. Its point lists and test counts were unchanged.

These files are project-authored and cleared for public release. They contain no private collaborator code or fixture. The implementation tests completeness in finite cases; they do not establish a probability of useful new native roots on general inputs.
