"""Seal the fixed full-sign audit and verify every reported divisor."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
freeze=json.loads((HERE/"five-point-all-signs-freeze.json").read_text())
for name,digest in freeze["sha256"].items():
    assert sha256((HERE/name).read_bytes()).hexdigest()==digest
raw=(HERE/"five-point-all-signs-rows.jsonl").read_bytes()
rs=[json.loads(line) for line in raw.splitlines()]
assert [(r["label"],r["n"]) for r in rs]==[(row[1],row[2]) for row in freeze["rows"]]
for r in rs:
    if r["factor"]:
        assert 1<r["factor"]<int(r["n"]) and int(r["n"])%r["factor"]==0
        replay=json.loads(subprocess.run([sys.executable,"-I",str(HERE/"five-point-all-signs.py"),r["n"]],
                cwd="/tmp",capture_output=True,text=True,check=True).stdout)
        assert replay["factor"]==r["factor"] and replay["address"]==r["address"]
    else:
        assert r["comparisons"]==8*16**5
print(json.dumps(dict(cohort="challenge-size known-factor balanced controls",inputs=len(rs),
                      proper_divisors=sum(bool(r["factor"]) for r in rs),
                      abscissa_comparisons=sum(r["comparisons"] for r in rs),
                      orientations_per_comparison=2,cpu=sum(r["cpu"] for r in rs),
                      sha256=sha256(raw).hexdigest()),indent=2))
