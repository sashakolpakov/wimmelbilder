"""Freeze public decimal inputs, or run a previously frozen panel one decimal at a time."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from flint import fmpz

HERE = Path(__file__).resolve().parent
MANIFEST = HERE / "three-point-section-manifest.json"
SOLVER = HERE / "three-point-section.py"
PROTOCOL = HERE / "three-point-section-protocol.md"


def holdout_prime(bits, row, slot):
    for nonce in range(10000):
        seed = f"three-point-holdout-20261216|{bits}|{row}|{slot}|{nonce}".encode()
        value = int.from_bytes(hashlib.shake_256(seed).digest(8), "big")
        value = (value % (1 << (bits-1))) | (1 << (bits-1)) | 1
        if fmpz(value).is_prime():
            return value
    raise RuntimeError("prime generation exhausted")


def freeze():
    source = json.loads((HERE / "cm-five-million-crossing-manifest.json").read_text())
    rows = [r for r in source["rows"] if r[0] in ("fresh", "matched", "solved", "hard")]
    for bits in (27, 29, 31, 33, 35, 37):
        for row in range(4):
            p = holdout_prime(bits, row, "p")
            q = holdout_prime(bits, row, "q")
            if p == q:
                q = holdout_prime(bits, row, "replacement")
                assert p != q
            rows.append(["new", f"new-{bits}-{row}", str(p*q)])
    assert len(rows) == 120
    hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
              for p in (SOLVER, PROTOCOL, Path(__file__))}
    with MANIFEST.open("x") as out:
        json.dump(dict(sha256=hashes, rows=rows), out, indent=2)
        out.write("\n")


def run(panel):
    manifest = json.loads(MANIFEST.read_text())
    for name, digest in manifest["sha256"].items():
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest() == digest
    output = HERE / f"three-point-section-{panel}.jsonl"
    with output.open("x") as out:
        for family, label, n in manifest["rows"]:
            if (family == "new") != (panel == "repeat"):
                continue
            child = subprocess.run([sys.executable, "-I", str(SOLVER), n],
                                   capture_output=True, text=True, check=True, cwd="/tmp")
            result = json.loads(child.stdout)
            if result["factor"]:
                g = result["factor"]
                assert 1 < g < int(n) and int(n) % g == 0
            out.write(json.dumps(dict(family=family, label=label, n=n, **result))+"\n")
            out.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("operation", choices=("freeze", "baseline", "repeat"))
    args = parser.parse_args()
    if args.operation == "freeze":
        freeze()
    else:
        run(args.operation)
