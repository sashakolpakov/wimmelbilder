"""Run fixed five-point sections and the frozen separate-curve scalar comparison."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SOLVER = HERE/"five-point-section.py"
FILES = (SOLVER, HERE/"three-point-section.py", HERE/"five-point-section-protocol.md",
         HERE/"three-point-section-manifest.json", Path(__file__))


def main():
    hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in FILES}
    with (HERE/"five-point-section-freeze.json").open("x") as f:
        json.dump(hashes, f, indent=2)
        f.write("\n")
    inputs = json.loads((HERE/"three-point-section-manifest.json").read_text())["rows"]
    times = {r["label"]:sum(r["cpu"].values())
             for r in map(json.loads,(HERE/"three-point-section-repeat.jsonl").read_text().splitlines())}
    with (HERE/"five-point-section-rows.jsonl").open("x") as out:
        for family, label, n in inputs:
            cmd = [sys.executable, "-I", str(SOLVER), n]
            def run(args):
                child = subprocess.run(args, cwd="/tmp", capture_output=True, text=True, check=True)
                result = json.loads(child.stdout)
                if result["factor"]:
                    assert 1 < result["factor"] < int(n) and int(n)%result["factor"] == 0
                return result
            row = dict(family=family, label=label, n=n, **run(cmd))
            if family == "new":
                row["scalar_allowance"] = times[label]
                row["scalar"] = run(cmd+[str(times[label])])
            out.write(json.dumps(row)+"\n")
            out.flush()


if __name__ == "__main__":
    main()
