"""Check the integer field polynomials, their two character witnesses, and all factor exits."""
from collections import Counter
from pathlib import Path
from math import isqrt
import json
import sys


def trimmed(f):
    while f and f[-1] == 0:
        f.pop()
    return f


def remainder(f, g, p):
    f = trimmed([c % p for c in f])
    inv = pow(g[-1], -1, p)
    while len(f) >= len(g):
        a = f[-1] * inv % p
        start = len(f)-len(g)
        for i, value in enumerate(g):
            f[start+i] = (f[start+i] - a*value) % p
        trimmed(f)
    return f


def coprime(f, g, p):
    f = trimmed([c % p for c in f])
    g = trimmed([c % p for c in g])
    while g:
        f, g = g, remainder(f, g, p)
    return len(f) == 1


def mulmod(f, g, basis, p):
    if not f or not g:
        return []
    product = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            product[i+j] += a*b
    return remainder(product, basis, p)


def power(f, e, basis, p):
    v = [1]
    while e:
        if e % 2:
            v = mulmod(f, v, basis, p)
        e //= 2
        f = mulmod(f, f, basis, p)
    return v


def evaluate(f, r, p):
    result = 0
    for c in reversed(f):
        result = (result*r+c) % p
    return result


def prime(p):
    return p >= 2 and all(p%d for d in range(2, isqrt(p)+1))


def check_field(field):
    p = 10009
    assert prime(p)
    basis = [c % p for c in field]
    assert len(basis) == 14 and basis[-1]
    x = [0,1]
    first = power(x, p, basis, p)
    diff = first+[0,0]
    diff[1] -= 1
    assert coprime(basis, diff, p)
    frobenius = first
    for _ in range(12):
        frobenius = power(frobenius, p, basis, p)
    assert frobenius == x


def legendre_row(case, p, r):
    f = case["F"]
    assert prime(p) and 3 <= p <= 1000 and 0 <= r < p and f[-1] % p
    assert coprime(f, [j*f[j] for j in range(1,len(f))], p)
    assert evaluate(f, r, p) == 0
    residues = [evaluate(case[key], r, p) for key in ("A","B")]
    assert all(residues)
    squares = {v*v%p for v in range(1,p)}
    return residues, [int(v not in squares) for v in residues]


def main(path):
    data = json.loads(Path(path).read_text())
    cases = data["cases"]
    for case in cases.values():
        if case["exit"] == "field":
            check_field(case["F"])
        else:
            assert 1 < case["factor"] < case["n"] and case["n"] % case["factor"] == 0
    output = []
    cited_witness_case = []
    for group in data["experiments"]:
        counts = Counter()
        hashes = set()
        seeds = set()
        for row in group["rows"]:
            case = cases[row["id"]]
            assert case["n"] == group["N"] and case["seed"] not in seeds
            seeds.add(case["seed"])
            counts["attempts"] += row["attempts"]
            assert row["attempts"] > 0
            if case["exit"] != "field":
                counts["factor_exits"] += 1
                continue
            rank_rows = set()
            hashes.add(tuple(case["F"]))
            for w in row["witnesses"]:
                vals, vector = legendre_row(case, w["prime"], w["root"])
                assert vals == [w["A_residue"],w["B_residue"]] and vector == w["row"]
                rank_rows.add(tuple(vector))
            assert len(rank_rows - {(0,0)}) == 2
            counts["rank_two"] += 1
            if group["sample"] == "fixed" and case["seed"] == 100:
                cited = [legendre_row(case,p,r)[1] for p,r in [(23,5),(31,2)]]
                assert cited == [[0,1],[1,0]]
                cited_witness_case.append(row["id"])
        assert seeds == set(range(100, 200 if group["sample"] == "fixed" else 120))
        counts["distinct_polynomials"] = len(hashes)
        output.append({"sample":group["sample"],"n":group["N"],**counts})
    assert cited_witness_case
    print(json.dumps({"groups":output,"distinct_input_seed_cases":len(cases),
                      "distinct_case_fields":sum(c["exit"]=="field" for c in cases.values()),
                      "cited_witness_case":cited_witness_case},indent=2))


if __name__ == "__main__":
    main(sys.argv[1])
