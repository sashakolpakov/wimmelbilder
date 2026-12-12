# Replaying the shared angular and residue samples

The three checks each print deterministic JSON. Run them from this evidence directory with Python 3, python-flint installed, and the path to the LattE integrale count executable as the single argument.

```sh
python3 check_native.py /path/to/count
python3 check_generate.py /path/to/count
python3 check_side.py /path/to/count
```

Compare their outputs to native-results.json, generate-results.json and side-results.json respectively. The native SHA-256 in native-results.json identifies the build used for the recorded run. The fixed-dimensional counter runs in a new temporary directory per call. The entry-point replay draws the multipliers itself in a subset of the tests and uses the same random ticket in the reference gap. The independent backend in check_side.py enumerates small fixtures. The large binary residue replay uses python-flint for divisor windows and zero angular coordinates. Its sampler accepts the number from side-input.json. Only the separate grader reads side-grade.json.

The file lattice.py comes from the archived secant-decoder evidence in research/2026-12-12-140238-380371Z-hourly-c5cb2580b5a6/secant-decoder/lattice.py. The protocols describe the counting and sampler checks. Runtime on these fixtures does not establish the asymptotic bit bound.
