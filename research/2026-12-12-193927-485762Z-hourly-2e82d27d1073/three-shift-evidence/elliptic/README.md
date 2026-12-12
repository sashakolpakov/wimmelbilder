# Replaying the formal-root descent controls

Use standard-library Python from this directory:

```sh
python3 -B check.py > replay.json
cmp results.json replay.json
python3 -B check_orbit.py > orbit-replay.json
cmp orbit-results.json orbit-replay.json
```

Both fresh replays match the registered result files byte for byte. The first registration precedes the core code and auxiliary-seed search. The second registration was saved after the core succeeded and before the arithmetic-origin branch experiment. All proposals and the lambda=2 verified-factor exit are retained.

`algebra.py` is the factor-free ring/descent implementation. `check_algebra.py` and `check_elliptic.py` are finite reference graders; native factors are deliberately confined to them. `check_orbit.py` computes its actual elliptic expressions over the formal algebra without native factors or square roots. `reference.md` records the conclusions and limitations.

The complete public inventory is in `manifest.json`. Intermediate `algebra-results.json` and the two local replay files are excluded because their content is redundant or disposable. No manuscript or Git action was performed by this numerical audit.
