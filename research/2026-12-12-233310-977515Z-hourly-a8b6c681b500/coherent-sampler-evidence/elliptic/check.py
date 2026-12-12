"""Exact public parity-bank control on elliptic curves over semiprimes."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd
import json


class Factor(Exception):
    pass


def vanishes(value, n):
    d = gcd(value, n)
    if 1 < d < n:
        raise Factor(d)
    return d == n


def add(p, q, n):
    if p is None:
        return q
    if q is None:
        return p
    x, y = p
    u, v = q
    if vanishes(u - x, n):
        if vanishes(y + v, n):
            return None
        assert vanishes(y - v, n)
        den, num = 2*y, 3*x*x-1
    else:
        den, num = u-x, v-y
    assert not vanishes(den, n)
    slope = num * pow(den, -1, n) % n
    a = (slope*slope-x-u) % n
    return a, (slope*(x-a)-y) % n


def mul(k, point, n):
    acc = None
    while k:
        if k % 2:
            acc = add(acc, point, n)
        k //= 2
        if k:
            point = add(point, point, n)
    return acc


def evaluate(x, y, n):
    return add(mul(x, (0, 1), n), mul(y, (1, 1), n), n)


def prob(m, p, k):
    return comb(m, k) * p**k * (1-p)**(m-k)


def run():
    primes = [11, 13, 17, 19, 29, 31, 37, 41, 43, 47]
    words = list(product(range(13), range(11)))
    masses = {(x, y): prob(12, F(1, 2**20), x)*prob(10, F(1, 4), y) for x,y in words}
    cells = list(product(range(2), repeat=2))
    base = {cell: sum(w for (x,y), w in masses.items() if (x % 2, y % 2) == cell) for cell in cells}
    assert sum(base.values()) == 1
    native = {p: {(x,y): evaluate(x,y,p) is None for x,y in words} for p in primes}
    report, true_hits, public_hits = [], 0, 0
    for p, q in combinations(primes, 2):
        assert gcd(16*23, p*q) == 1
        hit = {cell: F(0) for cell in cells}
        found = 0
        for x, y in words:
            asymmetric = native[p][x,y] != native[q][x,y]
            try:
                evaluate(x, y, p*q)
                returned = False
            except Factor as exc:
                assert 1 < exc.args[0] < p*q and (p*q) % exc.args[0] == 0
                returned = True
            assert not asymmetric or returned
            if asymmetric:
                hit[x%2,y%2] += masses[x,y]
            true_hits += int(asymmetric)
            found += int(returned)
        public_hits += found
        conditional = [hit[cell]/base[cell] for cell in cells]
        baseline, blind, optimum = sum(hit.values()), sum(conditional)/4, max(conditional)
        assert blind >= optimum/4
        report.append({"n": p*q, "baseline": str(baseline), "blind": str(blind),
                       "optimum":str(optimum), "public_returns":found})
    positive = [row for row in report if F(row["baseline"])>0]
    best = max(positive,key=lambda r:F(r["blind"])/F(r["baseline"]))
    return {"pairs": len(report), "positive_incidence":len(positive),
            "tested_words":len(report)*len(words), "asymmetric_terminal_points":true_hits,
            "proper_gcd_returns":public_hits, "asymmetric_misses":0, "rows":report,
            "largest_amplification_input":best["n"],
            "largest_blind_to_base_ratio": str(F(best["blind"])/F(best["baseline"]))}


if __name__=="__main__":
    print(json.dumps(run(),indent=2,sort_keys=True))
