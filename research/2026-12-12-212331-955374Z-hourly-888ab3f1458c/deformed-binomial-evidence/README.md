# Reproducing the cyclic-binomial controls

Run from this directory with Python 3.9 or later and the standard library.

```sh
python3 -B check.py > /tmp/deformed-binomial-replay.json
cmp /tmp/deformed-binomial-replay.json results.json
python3 -B cone_check.py > /tmp/deformed-cone-replay.json
cmp /tmp/deformed-cone-replay.json cone-results.json
```

`check.py` computes fraction-free lifted coefficients, grades its outputs against termwise rational Laurent constants on small moduli, and tests the 127-bit one-inverse formulas. A term with two factors scans one numerical index in the finite implementation. `cone_check.py` independently evaluates the two signed one-dimensional cone terms over a truncated modular ring and grades their difference against direct finite summation. The general bounded-dimensional lattice theorem is used in the proof. Neither program claims to supply a representation of the native cyclic projector.
