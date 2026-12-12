# Reproduce the donor-to-target comparison

The source is the results.json from the prospective four-modulus holdout, SHA-256 e8889d254a12f478dae2def47cb1cb8558b808162594a7fa3469121e102578e8. The retrospective plan distinguishes the previously seen 24-bit result and the single fixed 32-bit comparison. No new prime search was performed.

Pass the path to that original results.json in place of ORIGINAL in the following commands. Python 3 is sufficient for the primary computation. PARI/GP on PATH is needed only for the final independent implementation.

~~~sh
python3 prepare_redacted.py ORIGINAL > local-fixtures.json
cmp local-fixtures.json redacted_fixtures.json
python3 transfer.py redacted_fixtures.json > local-transfer.json
cmp local-transfer.json transfer_results.json
python3 check_original_outcomes.py ORIGINAL redacted_fixtures.json transfer_results.json > local-comparison.json
cmp local-comparison.json earlier_comparison.json
python3 pari_replay.py redacted_fixtures.json transfer_results.json > local-pari.json
cmp local-pari.json pari_replay.json
~~~

The transfer program receives only the redacted file. Its independent exhaustive scan tests all candidate principal products and checks the result against the class-key matches; that scan is verification overhead. The original outcome scorer runs separately. The PARI implementation obtains auxiliary roots by prime-field arithmetic, composes and reduces forms for every pair, and enumerates the exact norm of a generator at each match. Native residues and gcds agree up to global sign. During development the PARI accessor for its form object required conversion to a vector; the initial attempt produced no comparison results. All final checks use the same fixed comparison data.

The 32-bit negative result is retained. The 24-bit transfer recovered two already successful targets from input that withheld their points. The computational result concerns the information supplied to this test; the full earlier study was available when selecting the donors.
