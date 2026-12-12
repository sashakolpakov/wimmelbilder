# Reproducing the fixed-exponent prime-twist pilot

The directory contains all twelve moduli, the frozen protocol, the final scanner and its complete arm records. The two-arm scan calls PARI/GP; it requires Python with SymPy and a `gp` executable on the path. The independent replay requires Python with SymPy.

```sh
python3 fixtures.py > /tmp/odd-key-fixtures.json
cmp fixtures.json /tmp/odd-key-fixtures.json
python3 pilot.py fixtures.json /tmp/odd-key-records.json
cmp data.json /tmp/odd-key-records.json
python3 independent/verify.py . > /tmp/odd-key-audit.json
cmp independent/verified.json /tmp/odd-key-audit.json
```

The generator emits only the public moduli. The scanner always takes that modulus list and does not import the generator. The separate verifier uses primitive multiplication of ideal lattices and ordinary binary powering. Running it checks the public records, proposal streams and directly verified native factors without the primary PARI arithmetic.
