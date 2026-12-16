"""Full-sheet order tests on the 56 disclosed prime factors, with an independent power-relation check."""
import json
from math import gcd, lcm
from pathlib import Path

from flint import fmpz_poly

HERE = Path(__file__).resolve().parent


def action(power):
    residue = pow(4, power, 11)
    return pow(3, power, 7), min(residue, 11-residue)


table = {action(i): i for i in range(30)}
phi = {i: fmpz_poly.cyclotomic(i) for i in (1, 2, 3, 5, 6, 10, 15, 30)}


def norm_order(r, d):
    suborders = [r**(d//s)-1 for s in (2, 3, 5) if d % s == 0]
    return (r**d-1)//lcm(*suborders)


def check(r, q):
    n = r*q
    step = table[r % 7, min(r % 11, -r % 11)]
    d = 30//gcd(step, 30)
    M = int(phi[d](r))
    assert M == norm_order(r, d)
    bounds = []
    for j in range(30):
        e = 30//gcd(j, 30)
        h = e//gcd(e, d)
        t = next(i for i in range(d) if (i*step-j*h) % 30 == 0)
        bound = gcd(M, int(phi[e](n)), pow(n, h, M)-pow(r, t, M))
        # Second computation: use direct deck permutations at conductor 77,
        # each available single-prime norm sum, and all joint power relations.
        other = norm_order(r, d)
        if e == 1:
            other = gcd(other, n-1)
        for s in (2, 3, 5):
            if e % s == 0:
                total = sum(pow(n, a*e//s, M) for a in range(s))
                other = gcd(other, total)
        for i in range(d):
            native = pow(r, i, 7), min(pow(r, i, 11), -pow(r, i, 11) % 11)
            for b in range(1, e+1):
                if native == action(b*j):
                    other = gcd(other, pow(n, b, M)-pow(r, i, M))
        assert other == bound
        bounds.append(bound)
    return dict(prime=str(r), degree=d, max_bound=max(bounds), bounds=bounds)


if __name__ == "__main__":
    key = HERE.parent.parent/"cubic-reproducibility-audit"/"known-rsa"/"grading-key.json"
    data = []
    for row in json.loads(key.read_text()):
        p, q = int(row["p"]), int(row["q"])
        for r, s in ((p, q), (q, p)):
            data.append(dict(challenge=row["challenge"], **check(r, s)))
    summary = {}
    for degree in sorted({x["degree"] for x in data}):
        rows = [x["max_bound"] for x in data if x["degree"] == degree]
        summary[degree] = dict(axes=len(rows), excluded=rows.count(1), maximum=max(rows))
    Path(__file__).with_suffix(".json").write_text(json.dumps(dict(
        summary=summary, native=data), indent=2)+"\n")
    print(summary)
