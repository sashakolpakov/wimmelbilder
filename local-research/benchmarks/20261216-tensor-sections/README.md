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
