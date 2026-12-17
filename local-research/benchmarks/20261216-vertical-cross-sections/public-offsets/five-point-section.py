"""A five-point addition section on the fifth Cartesian power of a Weierstrass curve."""
from collections import defaultdict
from hashlib import shake_256
import importlib.util
import json
from math import gcd
from pathlib import Path
import sys
from time import process_time
from flint import fmpz_mod_poly_ctx

here = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("three_point", here / "three-point-section.py")
three = importlib.util.module_from_spec(spec)
spec.loader.exec_module(three)
WIDTH = 16


def curve(n):
    # The sole oracle for raw coordinates is the public decimal modulus.
    pairs = [tuple(three.ordinate(n, 2*i+j, "five-point-Weierstrass") for j in range(2))
             for i in range(5)]
    mat = [[x*x % n, x, 1, x*y % n, y, (y*y-x**3) % n] for x, y in pairs]
    for j in range(5):
        for i in range(j, 5):
            if mat[i][j]:
                three.check(mat[i][j], n, "interpolation pivot")
                break
        else:
            return None
        mat[i], mat[j] = mat[j], mat[i]
        unit = pow(mat[j][j], -1, n)
        mat[j] = [v*unit % n for v in mat[j]]
        for i in range(5):
            if i != j:
                coeff = mat[i][j]
                mat[i] = [(v-coeff*w) % n for v, w in zip(mat[i], mat[j])]
    a, b, c, d, e = [row[-1] for row in mat]
    h = pow(2, -1, n)
    a, b, c = (a+(h*d)**2) % n, (b+h*d*e) % n, (c+(h*e)**2) % n
    points = [(x, (y-h*(d*x+e)) % n) for x, y in pairs]
    assert all((y*y-((x+a)*x+b)*x-c) % n == 0 for x, y in points)
    disc = a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c
    if three.check(disc, n, "curve discriminant") == n:
        return None
    return a, b, points


def append_coordinate(items, table, a, b, n):
    # One inversion pays for every ordinary affine slope in a row.
    extended = []
    for address, P in items:
        extended.append((address+(0,), P))
        fast = []
        prod = 1
        for i, Q in enumerate(table[1:], 1):
            if Q is None:
                continue
            if P is None or P[0] == Q[0]:
                try:
                    V = three.add(P, Q, a, b, n)
                except three.Split as exc:
                    exc.local_address = address+(i,)
                    raise
                extended.append((address+(i,), V))
            else:
                den = (Q[0]-P[0]) % n
                fast.append((i, Q, den, prod))
                prod = prod*den % n
        if gcd(prod, n) > 1:
            for i, _, den, _ in fast:
                try:
                    three.check(den, n, "partial-sum slope denominator")
                except three.Split as exc:
                    exc.local_address = address+(i,)
                    raise
            raise ArithmeticError("nonunit batch without a nonunit entry")
        inv = pow(prod, -1, n)
        for i, Q, den, prefix in reversed(fast):
            slope = (Q[1]-P[1])*inv*prefix % n
            x = (slope*slope-a-P[0]-Q[0]) % n
            extended.append((address+(i,), (x, (slope*(P[0]-x)-P[1]) % n)))
            inv = inv*den % n
    return extended


def groups(tables, a, b, n):
    items = [((), None)]
    for table in tables:
        items = append_coordinate(items, table, a, b, n)
    out = defaultdict(list)
    for addr, P in items:
        if P is not None:
            out[sum(i != 0 for i in addr)].append((addr, P))
    return out


def product_poly(ring, entries):
    polys = [ring([-P[0], 1]) for _, P in entries]
    while len(polys) > 1:
        it = iter(polys)
        polys = [left*next(it, ring([1])) for left in it]
    return polys[0]


def search(n):
    stage = "setup"
    address = []
    start = process_time()
    times = {}
    def advance(name):
        nonlocal start, stage, address
        now = process_time()
        times[stage] = now-start
        stage, start, address = name, now, []
    try:
        made = curve(n)
        if made is None:
            return dict(factor=None, stage="singular interpolation or curve", address=[], cpu={"setup":process_time()-start})
        a, b, origins = made
        advance("clock")
        points = []
        for i, P in enumerate(origins):
            address = [i]
            points.append(three.mul(P, three.CLOCK, a, b, n))
        advance("single")
        tables = []
        for i, P in enumerate(points):
            address = [i]
            tables.append(three.multiples(P, 5*WIDTH, a, b, n)[:WIDTH+1])
        advance("left partial sums")
        left = groups(tables[:2], a, b, n)
        advance("right partial sums")
        right = groups(tables[2:], a, b, n)
        advance("polynomials")
        ring = fmpz_mod_poly_ctx(n)
        polys = {k:product_poly(ring, rows) for k, rows in left.items()}
        for arity in range(2, 6):
            advance(f"arity {arity}")
            for k, lrows in left.items():
                rrows = right.get(arity-k, [])
                if not rrows:
                    continue
                for offset in range(0, len(rrows), 256):
                    part = rrows[offset:offset+256]
                    values = polys[k].multipoint_evaluate([P[0] for _, P in part])
                    batch = 1
                    for val in values:
                        batch = batch*int(val) % n
                    if gcd(batch, n) == 1:
                        continue
                    for (raddr, R), val in zip(part, values):
                        if gcd(int(val), n) > 1:
                            for laddr, L in lrows:
                                address = list(laddr+raddr)
                                three.compare(L, R, n)
        times[stage] = process_time()-start
        return dict(factor=None, stage="exhausted", address=[], cpu=times)
    except three.Split as exc:
        times[stage] = process_time()-start
        assert 1 < exc.factor < n and n % exc.factor == 0
        return dict(factor=exc.factor, stage=stage, operation=exc.operation,
                    address=getattr(exc, "local_address", address), cpu=times)


def scalar(n, budget):
    start = process_time()
    index = 0
    try:
        made = three.curve(n, "scalar-control")
        if made is None:
            return dict(factor=None, index=index, cpu=process_time()-start, operation="singular")
        a, b, points = made
        P = three.mul(points[0], three.CLOCK, a, b, n)
        Q = None
        while process_time()-start < budget and P is not None:
            for _ in range(16):
                index += 1
                Q = three.add(Q, P, a, b, n)
        return dict(factor=None, index=index, cpu=process_time()-start)
    except three.Split as exc:
        return dict(factor=exc.factor, index=index, cpu=process_time()-start, operation=exc.operation)


if __name__ == "__main__":
    n = int(sys.argv[1])
    print(json.dumps(search(n) if len(sys.argv)==2 else scalar(n, float(sys.argv[2]))))
