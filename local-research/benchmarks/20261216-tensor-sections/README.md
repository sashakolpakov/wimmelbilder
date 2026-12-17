# Replaying the curve tensor benchmarks

The signed two-torsion benchmark compares independent origins with powers of one origin. The relative Miller benchmark compares curve-derived elements with a Cayley control in the same quadratic algebra. Each solver receives public moduli and a fixed sampling rule. The post-run graders read the known divisors of the historical or generated inputs.

The [section comparison and decision](tensor-slice-choice-results.md) gives the qualifying criterion and the scope of the retrospective probability estimates. The [relative Miller results](miller-relative-results.md) report the direct comparison and the small positive control. The [native-grade report](miller-relative-native-grade.md) checks the saved Miller lanes. The [independent CM computation](cm-tensor-independent-grade.py) checks the 504 field/prime combinations against the [original CM bounds](cm-tensor-image-frontier.json).

## Inputs and receipts

The canonical hard panel is in `user-rsa-28-decimals.tsv`. The two JSON input manifests preserve the labels and order used in the saved streams. The historical and size-matched grading key files in this directory each contain only the 28 entries used by the corresponding grader. The signed-torsion protocol includes a separate 16-input ordinary small cohort and two fixed known-split inputs.

The signed-torsion sign-word receipts live beside their protocol in `signed-torsion-26/`. The relative Miller report for each input is paired with a lane record giving its modulus and powered elements. Within each cohort, the label and the SHA-256 of the decimal modulus identify the pair. Saved CPU and wall times describe the recorded runs.

## Reproduction

The scripts use Python and python-flint. The CM norm-form grade additionally uses the PARI/GP executable `gp`. Imports were checked with Python 3.14.6 and python-flint 0.9.0. The following commands run from a copy of this benchmark directory. Both solvers write their per-input receipts as they finish.

```sh
python3 signed-torsion-26/run_tensor.py
python3 signed-torsion-26/solved_replay.py run
python3 signed-torsion-26/grade.py
python3 signed-torsion-26/solved_replay.py grade
python3 signed-torsion-26/summarize.py
for cohort in hard solved matched; do
    python3 miller-relative-tensor.py "$cohort" \
        --lanes "miller-relative-$cohort-lanes.jsonl" > "miller-relative-$cohort.jsonl"
done
python3 miller-relative-native-grade.py > miller-relative-native-grade.json
```

The original signed-torsion protocol and solver hashes can be checked inside `signed-torsion-26/` with `shasum -a 256 -c freeze.sha256`. The directory-wide `SHA256SUMS` lists the digests of the archived inputs, receipts, scripts and reports.

## Rational cyclic kernels and quotient curves

The [kernel theorem and numerical protocols](cm-rational-kernel-section.md) give the conditions under which a single shared cyclic kernel distinguishes the two primes. The [base-field affine audit](cm-line-affine-grade.md) checks the order and the section separately. The [nine-field census](cm-velu-role-census.md) counts lines using the known divisors after the modulus-only run. The [quadratic-algebra protocol](cm-five-quadratic-protocol.md) records the settings fixed before that repeat. The [quadratic results](cm-five-quadratic-results.md) include the independent native grade and the 512-start control. The three large cohorts keep the same moduli as above.

To check the saved base-field stream with PARI/GP and the supplied historical and generated grading keys, use the following commands from the benchmark directory.

```sh
python3 cm-line-affine-grade.py > affine-replay.json
python3 cm-five-kernel-local-grade.py > kernel-replay.json
python3 cm-velu-role-census.py --grade > census-replay.json
python3 cm-five-velu-replay.py > quotient-replay.json
python3 cm-five-quadratic-native-grade.py > quadratic-native-replay.json
```

For a new base-field search, run `cm-line-small-generator.py`, `cm-line-section-blind.py` and `cm-velu-line-blind.py` in a separate copy. The stored wall and CPU timings are specific to each run. The quadratic repeat uses the archived base-field stream as its input manifest and checks its post-run digest. To rerun it on those original labels, use a fresh copy with the archived stream intact.

```sh
for cohort in hard solved matched small sanity; do
    python3 cm-five-quadratic-section.py "$cohort" > "cm-five-quadratic-$cohort.jsonl"
done
python3 cm-five-quadratic-seal.py > renewed-quadratic-seal.json
```
