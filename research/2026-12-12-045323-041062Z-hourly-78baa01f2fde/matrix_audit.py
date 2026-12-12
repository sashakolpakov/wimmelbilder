"""Examine every written principal shear row, including the final row's extra labels."""
import hashlib
import json
import math
import sys
from pathlib import Path

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form


def rank_mod_two(rows):
    pivots = {}
    for row in rows:
        bits = sum((value % 2) << i for i,value in enumerate(row))
        while bits:
            pivot = bits.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = bits
                break
            bits ^= pivots[pivot]
    return len(pivots)


def audit(path):
    data = path.read_bytes()
    panel = json.loads(data)
    N, M = panel["N"], panel["M"]
    acquired = panel["shear_acquisition"]
    u = acquired["u"]
    exponent = 0
    while 3**exponent < u:
        exponent += 1
    assert 3**exponent == u
    oriented = []
    for row in acquired["rows"]:
        v, t = row["v"], row["t"]
        assert t*t+M == u*v and math.gcd(v,6*M) == 1
        factors = dict(row["factors"])
        assert math.prod(p**a for p,a in factors.items()) == v
        factors[3] = exponent
        vector = {}
        for p,a in factors.items():
            r = -t % p
            assert r*r % p == -M % p and r != 0
            vector[p] = a if 2*r < p else -a
        oriented.append(vector)
    labels = sorted(set().union(*oriented))
    rows = [[row.get(p,0) for p in labels] for row in oriented]
    diagonal = smith_normal_form(Matrix(rows),domain=ZZ)
    smith = [abs(int(diagonal[j,j])) for j in range(min(diagonal.shape)) if diagonal[j,j]]
    rank2 = rank_mod_two(rows)
    assert rank2 == sum(x%2 for x in smith)
    return {"N":N,"index":panel["index"],"bits":panel["bits"],
            "input_sha256":hashlib.sha256(data).hexdigest(),"prime_labels":labels,
            "oriented_rows":rows,"rank_rational":len(smith),"rank_mod_two":rank2,
            "smith_nonzero":smith,"two_primary_saturation_index":
            math.prod(s & -s for s in smith)}


if __name__ == "__main__":
    paths=sorted(Path(sys.argv[1]).glob("panel-*/search.json"))
    assert paths
    print(json.dumps([audit(p) for p in paths],indent=2))
