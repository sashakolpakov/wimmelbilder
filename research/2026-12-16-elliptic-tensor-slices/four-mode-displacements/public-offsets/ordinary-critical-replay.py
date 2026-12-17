"""Replay a single enrolled arithmetic test on decimal moduli supplied on stdin."""
import argparse
import json
import sys
from pathlib import Path
from runpy import run_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("test", choices=("original", "unit", "elliptic", "winding"))
    test = parser.parse_args().test
    sources = {
        "original": "ordinary-critical-score-benchmark.py",
        "unit": "ordinary-critical-all-harmonics.py",
        "elliptic": "ordinary-critical-cross-slice-slopes.py",
        "winding": "ordinary-critical-winding.py",
    }
    methods = run_path(str(Path(__file__).with_name(sources[test])))
    for line in sys.stdin:
        n = int(line.strip())
        if test in ("original", "unit"):
            d = methods["certified_arm"](n)
            screen = methods["class_screen" if test == "original" else "screen"]
            row = {"n": str(n), "D": str(d), **screen(n, d)}
        else:
            row = methods["solve"](n)
        for factor in row.get("proper_divisors", row.get("factors", [])):
            divisor = int(factor)
            if not (1 < divisor < n and n % divisor == 0):
                raise ArithmeticError("Invalid proper divisor in the replay output")
        print(json.dumps(row, separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()
