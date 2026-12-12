# Reproducing the odd-square calibration checks

The primary protocol fixes the four composite inputs, raw inverse-prime row law, cutoff values and sampling seed. The supplemental protocol was written after the primary results and before running its marked checks. Both scripts use only the Python standard library.

Run the following commands from this archive directory with Python 3.

```sh
python3 check.py > replay.json
cmp replay.json results.json
python3 check_marked.py > marked-replay.json
cmp marked-replay.json marked-results.json
```

The independent reviewer reran both scripts and compared the complete output bytes. The finite marked calculation checks the complete-model band identity and the truncated calibration mean. The 110 raw row prefixes retain lifts divisible by the field prime. The manuscript identifies where its signed ensemble estimate is still required.
