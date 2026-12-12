"""Export the public helper primes on the two largest prior panels."""
import hashlib
import json
import sys
from pathlib import Path

raw = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest() == "e8889d254a12f478dae2def47cb1cb8558b808162594a7fa3469121e102578e8"
panels = sorted(json.loads(raw)["panels"], key=lambda panel: panel["N"])[-2:]
output = [
    {"N": p["N"], "rectangles": [
        {"lower": row["lower_primes"], "upper": upper["upper_primes"], "v": upper["v"]}
        for row in p["lowers"] for upper in row["upper"]
    ]}
    for p in panels
]
print(json.dumps(output, indent=2))
