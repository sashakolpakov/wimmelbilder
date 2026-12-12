# Reproducing the paired helper comparison

The primary acquisition requires Python with SymPy and PARI/GP on the path. The original run used CPython 3.14.6, SymPy 1.14.0 and GP 2.17.4. Run the commands from this evidence directory and supply a new output directory.

```sh
python3 -B reproduce.py /tmp/reproduced-spread-helpers
```

This verifies the seven pre-run pins in `freeze.json`, runs the twelve capped primary jobs, compares all 12 mathematical output files byte for byte, repeats every seed and class calculation with an independent implementation, and verifies 276 retained element-order certificates with PARI. The original prime-arm data and arithmetic routines are immutable copies of the previously published files. All newly assigned draws are generated from a modulus alone. The number of prime candidates probed, their Jacobi and gcd results, each helper, each raw form-proposal count, and all native decisions are in `primary/input-*.json`. The recorded primary checksum lock includes measured runtimes, which vary by machine.

For a separate run of the post-lock, time-limited group calculation use the command below. It does not feed any data into the acquisition.
```sh
python3 -B mechanism.py /tmp/reproduced-spread-helpers > /tmp/repeated-field-diagnostics.json
```

The preliminary `quadclassunit` bound is two seconds and the full certification call is capped at one second per field. These wall-clock outcomes can differ by hardware or system load. `verify_diagnostics.py` audits the retained exponent-order proofs independently of those timeouts and uses `mechanism.json` as published.
