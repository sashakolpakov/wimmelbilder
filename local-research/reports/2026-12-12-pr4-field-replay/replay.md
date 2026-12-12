# Replaying the degree-13 field experiments in PR 4

Alexander Kolpakov — Thanksgiving 2026

On 12 December we extracted the merged local-research directory at commit 1126f7220dbf766df6f49cfd998a790f73747cba into an empty directory. We used the two original benchmark entry points, including their input choices, seeds, search cap and anchor selection. We reran the original report verifier for the fixed sample. We also generated the attached integer polynomials and witnesses so the finite claim can be checked independently of the field generator.

| Experiment | Seeds | Fields with two independent local sign witnesses | Direct factor exits | Irreducibility proposals, all exits |
|---|---:|---:|---:|---:|
| Fixed input 11,413 | 100 | 97 | 3 | 1,323 |
| Five inputs, 20 seeds each | 100 | 97 | 3 | 1,421 |

The runs share all 20 seed/input pairs at 11,413 in the second experiment. Together they contain 180 distinct seed/input pairs and 175 field-producing pairs. On input 11,413 seed 100, the prime/root witnesses (23,5) and (31,2) give rows (0,1) and (1,0). Each rank-two certificate rules out all three nonempty binary square relations on the two named elements in its field.

The standard-library Python verifier checks that the field polynomial has degree 13 and irreducible reduction at 10,009. It checks the squarefree reduction at each witness prime, the stated root, the nonzero residues of both elements and their independent square/nonsquare signs. It verifies every reported proper divisor and recomputes the rank totals, distinct polynomial counts and sample overlap. It uses ordinary polynomial arithmetic and square tables independently of FLINT. The proposal counters are recovered from the original generator by rerunning each seed.

The original test runner discovered 103 tests, with 101 passing and two CUDA comparisons skipped because no usable CUDA binary or NVIDIA GPU was available. The replay ran under Python 3.14.6 and python-flint 0.9.0. The environment had NumPy 2.4.4 and SciPy 1.17.1, whereas the original requirements list 1.26.4 and 1.11.4. Wall-clock entries in the report files are local measurements. The CPU certificate checks use exact integer arithmetic.

For reproduction, place the contents of this evidence directory in a directory named pr4-field-replay adjacent to local-research in the pinned checkout and run

~~~sh
python local-research/run.py benchmark benchmark_balanced_field_study
python local-research/run.py benchmark benchmark_balanced_field_multiinput
python local-research/run.py module relation_study.verify_report
python local-research/run.py test
python pr4-field-replay/extract_cases.py . > pr4-field-replay/certificates.json
python pr4-field-replay/verify_certificates.py pr4-field-replay/certificates.json
~~~

The final command also runs directly on the archived certificate file without the original checkout or any third-party Python modules. Every tested input is below the asymptotic source's size guard, and the experiments use its specially chosen first matching anchors. Generalizing this observation to a probability of obtaining useful relations on the full source distribution would require an additional proof.
