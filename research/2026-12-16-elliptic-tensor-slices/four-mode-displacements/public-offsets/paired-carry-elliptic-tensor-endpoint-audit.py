"""Recompute the first hard endpoint with projective coordinates and explicit signed products."""
import hashlib
import json
import math
from pathlib import Path

from flint import fmpz


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "paired-carry-elliptic-tensor-matched-hard.jsonl"
FREEZE = HERE / "paired-carry-elliptic-tensor-freeze.json"


def double(point, a, n):
    x, y, z = point
    s = 4*x*y*y % n
    m = (3*x*x + a*pow(z, 4, n)) % n
    xx = (m*m - 2*s) % n
    return xx, (m*(s-xx)-8*pow(y, 4, n)) % n, 2*y*z % n


def add_original_mark(point, n):
    # The affine addend is (0,1). The caller uses a left-to-right binary ladder.
    x, y, z = point
    h = -x % n
    r = (pow(z, 3, n) - y) % n
    hh = h*h % n
    hhh = h*hh % n
    v = x*hh % n
    xx = (r*r-hhh-2*v) % n
    return xx, (r*(v-xx)-y*hhh) % n, z*h % n


def abscissa(a, multiplier, n):
    point = (0, 1, 1)
    for digit in bin(multiplier)[3:]:
        point = double(point, a, n)
        if digit == '1':
            point = add_original_mark(point, n)
    x, y, z = point
    assert math.gcd(z, n) == 1
    assert (y*y-x*x*x-a*x*pow(z, 4, n)-pow(z, 6, n)) % n == 0
    return x*pow(z, -2, n) % n


def explicit_product(slots, n):
    # A Gray-code traversal changes precisely one sign at each step.
    current = fmpz(sum(slots))
    twice = [fmpz(2*v) for v in slots[1:]]
    mod = fmpz(n)
    total = current % mod
    for i in range(1, 1 << len(twice)):
        lowbit = i & -i
        step = twice[lowbit.bit_length()-1]
        current += step if i & (lowbit << 1) else -step
        total = total*current % mod
    return int(total)


def main():
    raw = SOURCE.read_bytes().splitlines()[0]
    row = json.loads(raw)
    n = int(row["n"])
    freeze = json.loads(FREEZE.read_bytes())
    manifest = "ordinary-critical-cross-slice-freeze.json"
    inputs = (HERE / manifest).read_bytes()
    assert hashlib.sha256(inputs).hexdigest() == freeze["source_sha256"][manifest]
    assert any(v[1] == "matched-hard-0" and int(v[2]) == n for v in json.loads(inputs)["rows"])
    clock = math.lcm(*range(1, 257))
    results = {}
    for family, native in row["families"].items():
        if family == "curve_power":
            slots = [abscissa(1, clock*i, n) for i in range(1, 25)]
        else:
            assert family == "external_product"
            slots = [abscissa(i, clock, n) for i in range(1, 25)]
        assert slots == [int(x) for x in native["slots"]]
        reference = next(s for s in native["screens"] if s["arity"] == 24)
        product = explicit_product(slots, n)
        g = math.gcd(product, n)
        assert product == int(reference["product_residue"]) and g == int(reference["product_gcd"])
        results[family] = dict(coordinates=len(slots), signed_choices=1 << 23, product_gcd=str(g))
    print(json.dumps(dict(label="matched-hard-0", bits=n.bit_length(),
                          source_first_line_sha256=hashlib.sha256(raw).hexdigest(),
                          families=results), indent=2))


if __name__ == "__main__":
    main()
