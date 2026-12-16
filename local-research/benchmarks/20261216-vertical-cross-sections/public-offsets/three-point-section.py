"""Search an addition section of E^3. CLI input is a single decimal modulus."""
import hashlib
import json
from math import gcd, lcm
import sys
from time import process_time
from flint import fmpz_mod_poly_ctx

WIDTH = 32
CLOCK = lcm(*range(1, 44))


class Split(Exception):
    def __init__(self, factor, operation):
        self.factor = factor
        self.operation = operation


def check(value, n, operation):
    divisor = gcd(value, n)
    if 1 < divisor < n:
        raise Split(divisor, operation)
    return divisor


def ordinate(n, index, seed):
    base = f"three-point-section-v1|{seed}|{n}|{index}|".encode()
    width = (n.bit_length()+7)//8
    limit = (1 << (8*width))//n*n
    for attempt in range(10000):
        value = int.from_bytes(hashlib.shake_256(base+str(attempt).encode()).digest(width), "big")
        if value < limit:
            return value % n
    raise ArithmeticError("ordinate rejection limit")


def curve(n, seed):
    ys = [ordinate(n, i, seed) for i in range(3)]
    c = ys[0]**2 % n
    linear_sum = (ys[1]**2 - 1 - c) % n
    a = (ys[2]**2 - 8 - c - 2*linear_sum)*pow(2, -1, n) % n
    b = (linear_sum - a) % n
    disc = a*a*b*b - 4*b**3 - 4*a**3*c - 27*c*c + 18*a*b*c
    if check(disc, n, "discriminant") == n:
        return None
    points = list(enumerate(ys))
    assert all((y*y - ((x+a)*x+b)*x - c) % n == 0 for x, y in points)
    return a, b, points


def add(P, Q, a, b, n):
    if P is None or Q is None:
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u:
        if y == v:
            if y == 0:
                return None
            den, num = 2*y, 3*x*x+2*a*x+b
        else:
            check(y-v, n, "equal/opposite orientations")
            if (y+v) % n:
                raise ArithmeticError("invalid equal-abscissa pair")
            return None
    else:
        den, num = u-x, v-y
    check(den, n, "slope denominator")
    slope = num*pow(den, -1, n) % n
    w = (slope*slope-a-x-u) % n
    return w, (slope*(x-w)-y) % n


def mul(P, k, a, b, n):
    Q = None
    for bit in bin(k)[2:]:
        Q = add(Q, Q, a, b, n)
        if bit == "1":
            Q = add(Q, P, a, b, n)
    return Q


def multiples(P, cap, a, b, n):
    points = [None, P]
    for _ in range(2, cap+1):
        points.append(add(points[-1], P, a, b, n))
    return points


def compare(P, Q, n):
    if P is None or Q is None:
        return
    if check(P[0]-Q[0], n, "abscissa coincidence") == n:
        check(P[1]-Q[1], n, "equal/opposite orientations")


def search(n, seed="primary"):
    if n < 5 or n % 2 == 0:
        raise ValueError("expected an odd modulus of at least 5")
    times = {}
    stage = "setup"
    location = []
    started = process_time()

    def advance(name):
        nonlocal stage, started, location
        now = process_time()
        times[stage] = now-started
        stage, started, location = name, now, []

    try:
        made = curve(n, seed)
        if made is None:
            return dict(factor=None, stage="globally singular", address=[], cpu={"setup": process_time()-started})
        a, b, origins = made
        advance("clock")
        points = []
        for index, P in enumerate(origins):
            location = [index]
            points.append(mul(P, CLOCK, a, b, n))
        advance("single")
        tables = []
        for index, P in enumerate(points):
            location = [index]
            tables.append(multiples(P, 3*WIDTH, a, b, n))
        advance("pair")
        for left, right in ((0, 1), (0, 2), (1, 2)):
            for i, P in enumerate(tables[left][1:WIDTH+1], 1):
                for j, Q in enumerate(tables[right][1:WIDTH+1], 1):
                    location = [left, right, i, j]
                    compare(P, Q, n)
        advance("triple")
        ring = fmpz_mod_poly_ctx(n)
        poly = ring([1])
        for R in tables[2][1:WIDTH+1]:
            if R is not None:
                poly *= ring([-R[0], 1])
        for i, P in enumerate(tables[0][1:WIDTH+1], 1):
            for j, Q in enumerate(tables[1][1:WIDTH+1], 1):
                location = [i, j]
                total = add(P, Q, a, b, n)
                if total is None or gcd(int(poly(total[0])), n) == 1:
                    continue
                for k, R in enumerate(tables[2][1:WIDTH+1], 1):
                    location = [i, j, k]
                    compare(total, R, n)
        times[stage] = process_time()-started
        return dict(factor=None, stage="exhausted", address=[], cpu=times)
    except Split as split:
        times[stage] = process_time()-started
        assert 1 < split.factor < n and n % split.factor == 0
        return dict(factor=split.factor, stage=stage, address=location, operation=split.operation, cpu=times)


if __name__ == "__main__":
    print(json.dumps(search(int(sys.argv[1]))))
