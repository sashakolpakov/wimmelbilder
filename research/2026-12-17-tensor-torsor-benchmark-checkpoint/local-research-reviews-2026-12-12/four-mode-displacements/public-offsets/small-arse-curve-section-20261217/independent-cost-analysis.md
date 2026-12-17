# Independent cost audit of the generated-input pilot

The original run completed 201 of 480 planned cells in 67 complete three-bound groups. The rows form the exact frozen matrix prefix, with 20 shared origins and no incomplete terminal line. The two 16-digit fixtures have 42 cells each; the other three fixtures have 39 each. The remaining 279 cells were not started.

The [independent receipt](independent-cost-grade.json) verifies public-input, source, calibration, freeze, row and summary commitments; matrix order; shared-origin consistency; one-time setup charges; cache progression; and all recorded cost sums. Arithmetic grading is separate. This audit did not import or execute the runner, read or hash the private grading file, or modify any worker.

| Recorded cost | CPU seconds |
|---|---:|
| Shared origin/model/cache setup | 0.008776 |
| Scalar multiplication | 135.414000 |
| All twelve sections together | 0.017931 |
| Other work inside cell timers | 0.003188 |
| Sum of cell charges | 135.443895 |
| Total timed process interval | 137.594514 |

Cell totals already contain the component charges: adding geometry, scalar or section CPU to them would double count. Origin generation is charged once per input/seed, and model/cache setup once per curve. All three bounds reuse one scalar cache, so their timings are incremental, not independent cold starts. The aggregate section timer also contains witness assembly and a cache-size query; individual marginal section costs were not recorded. See [runner](run-pilot.py), lines 187–235.

The process timer excludes imports, clock generation, calibration and freeze writing, and ends before row hashing and summary serialization. Its 2.150619-second excess over cell charges includes untimed-per-cell work such as serialization and reporting; no finer attribution is recorded. See runner lines 126–172 and 252–264.

Wall time was 302.725131 seconds: 2.725131 seconds beyond a literal hard 300-second maximum. The frozen policy checks the deadline between complete three-bound groups, so this is a soft cutoff. Final group alignment and elapsed time agree with that policy, but no group-start timestamps independently reconstruct the precise cutoff decision.

The last cell was generated-arse-16-02 / seed 3 / a=2 / bound 8191. The next unstarted cell is generated-arse-50-01 / seed 3 / a=2 / bound 255. Unstarted cells are unobserved, not failed or zero-hit trials. All 201 recorded rows contain all twelve result fields; this is an accounting observation, not an independence or arithmetic claim.
