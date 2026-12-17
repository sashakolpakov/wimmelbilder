"""Run the two frozen orbit depths, writing only to stdout."""

import argparse
import csv
import json
from pathlib import Path
from runpy import run_path
from time import perf_counter, process_time

here = Path(__file__).resolve().parent
boundary = run_path(str(here / "elliptic-hessian-boundary.py"))
core = boundary["core"]


def solve(cohort, label, n):
    short = core["solve_one"](label, cohort, n)
    arms = {}
    start = process_time()
    wall = perf_counter()
    lcm = core["L"]
    for name, m in (("raw", 1), ("N2-1", n*n-1), ("L256", lcm),
                    ("L256(N2-1)", lcm*(n*n-1))):
        a, b = [boundary["affine_prefix"](n, s, m) for s in (0, 1)]
        scans = ((a[0], b[0], False), (a[0], a[0], True), (b[0], b[0], True))
        shallow = short["arms"][name]
        reference = [shallow["cross"], *shallow["within"]]
        tallies = []
        for (x, y, same), expected in zip(scans, reference):
            check = boundary["scan"](n, x[:65], y[:65], same)
            assert (check["cells"], check["proper"], check["whole"]) == (
                expected["compared"], expected["proper_cells"], expected["whole_cells"])
            tallies.append(boundary["scan"](n, x, y, same))
        arms[name] = dict(regular_lengths=[len(a[0]), len(b[0])],
                          guards=[a[1], b[1]], cross=tallies[0], within=tallies[1:])
    return dict(cohort=cohort, label=label, n=str(n), short=short, deep=arms,
                deep_cpu_seconds=process_time()-start, deep_wall_seconds=perf_counter()-wall)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort")
    parser.add_argument("--id", help="select an input by its exact panel label")
    parser.add_argument("--integer", type=int, help="use this modulus instead of the panels")
    args = parser.parse_args()
    if args.integer is not None:
        if args.integer < 5:
            parser.error("expected an odd composite modulus >=5")
        print(json.dumps(solve("custom", "custom", args.integer)))
    else:
        with (here / "hessian-inputs.tsv").open() as f:
            rows = [row for row in csv.DictReader(f, delimiter="\t")
                    if (args.cohort is None or row["cohort"] == args.cohort)
                    and (args.id is None or row["id"] == args.id)]
        if not rows:
            parser.error("no matching panel inputs")
        for row in rows:
            print(json.dumps(solve(row["cohort"], row["id"], int(row["n"]))), flush=True)
