# Evidence and replay

Both suites use the Python standard library. From this directory run:

```sh
python3 -B check.py > /tmp/real-spectrum-replay.json
cmp /tmp/real-spectrum-replay.json results.json
python3 -B phase_check.py > /tmp/quadratic-phase-replay.json
cmp /tmp/quadratic-phase-replay.json phase-results.json
```

The first script imports `chart.py`. Its factor searches receive a modulus, public signed integer bases and a bound. Its 150-bit matrix was constructed with a grading factor to test the search against an integer-index near zero. `phase_check.py` uses an independent interval-arctangent and continued-fraction method, integer trace recurrences and signs, and companion/adjacency matrices. Both large matrices test normalized cancellations; the actual absolute-small-trace examples are identified separately. The arbitrary-dimensional algebraic preprocessing is established in the proof.
