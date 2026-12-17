"""Second clock budget for the immutable five-point procedure."""
import concurrent.futures
from hashlib import sha256
import importlib.util
import json
from math import lcm
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
NAME = "five-point-clock"
BOUND = 1021


def solve(n):
    spec = importlib.util.spec_from_file_location("five", HERE/"five-point-section.py")
    five = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(five)
    five.three.CLOCK = lcm(*range(1, BOUND+1))
    return five.search(n)


def run(row):
    family, label, decimal = row
    child = subprocess.run([sys.executable, "-I", str(Path(__file__).resolve()), decimal],
                           capture_output=True, text=True, check=True, cwd="/tmp")
    receipt = json.loads(child.stdout)
    g = receipt["factor"]
    assert g is None or (1 < g < int(decimal) and int(decimal)%g == 0)
    return dict(family=family, label=label, n=decimal, **receipt)


def panel():
    inputs = HERE/"three-point-section-manifest.json"
    files = [inputs, Path(__file__), HERE/"five-point-section.py", HERE/"three-point-section.py"]
    settings = dict(bound=BOUND, width=16, prediction="A larger smooth clock increases ordinary small-control coverage; all hard inputs have the same budget.",
                    hashes={p.name:sha256(p.read_bytes()).hexdigest() for p in files})
    with (HERE/(NAME+"-freeze.json")).open("x") as f:
        json.dump(settings, f, indent=2)
        f.write("\n")
    with (HERE/(NAME+"-rows.jsonl")).open("x") as out:
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as workers:
            for row in workers.map(run, json.loads(inputs.read_text())["rows"]):
                out.write(json.dumps(row)+"\n")
                out.flush()


if __name__ == "__main__":
    if sys.argv[1:] == ["panel"]:
        panel()
    else:
        print(json.dumps(solve(int(sys.argv[1]))))
