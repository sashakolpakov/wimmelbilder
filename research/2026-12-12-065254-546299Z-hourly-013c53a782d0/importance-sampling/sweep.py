"""Fit every moving Jacobi window on one band. The builder never takes a modulus N."""
import argparse
import json
import math
import random
from collections import defaultdict
from fractions import Fraction

from sampler import FactoredUniform, clipped_lambda, gcd_coin, multipliers, pick_odd


def propose_locations(Y, bands, source, rng):
    level = rng.randrange(bands)
    d, primes = source.dyadic(level)
    if d <= 1 or d > 2 * Y or not d % 2 or len(set(primes)) != len(primes):
        return None
    low, count = multipliers(0, 2 * Y, d)
    h = pick_odd(rng, low, count)
    j = pick_odd(rng, low, count)
    if not gcd_coin(rng, d * h * j):
        return None
    return d * h * h, d * j * j, bands * (1 << level) * count * count


def build_table(Y, samples, seed=None, audit=False):
    if Y < 1 or samples < 1:
        raise ValueError("positive scale and sample count required")
    rng = random.Random(seed) if seed is not None else random.SystemRandom()
    source = FactoredUniform(rng)
    bands = (2 * Y).bit_length()
    changes = defaultdict(lambda: [0, 0])
    changes[Y + 1]
    changes[2 * Y + 1]
    # A dense array is used only in the independent direct-membership audit.
    direct = [[0, 0] for _ in range(Y)] if audit else None
    for _ in range(samples):
        ticket = propose_locations(Y, bands, source, rng)
        if ticket is None:
            continue
        r, s, weight = ticket
        for channel, (x, z) in enumerate(((4 * r, 4 * s), (r, 4 * s))):
            start = max(Y + 1, x, z)
            stop = min(2 * Y, min(x, z) + Y - 1)
            if start <= stop:
                changes[start][channel] += weight
                changes[stop + 1][channel] -= weight
            if audit:
                for y in range(Y + 1, 2 * Y + 1):
                    if y - Y < x <= y and y - Y < z <= y:
                        direct[y - Y - 1][channel] += weight
    bounds = sorted(changes)
    v = c = 0
    records = []
    for start, end in zip(bounds, bounds[1:]):
        add_v, add_c = changes[start]
        v, c = v + add_v, c + add_c
        if audit:
            assert all(direct[y-Y-1] == [v,c] for y in range(start,end))
        lam = clipped_lambda(Fraction(v, samples), Fraction(c, samples))
        records.append([start, end - 1, v, c, str(lam)])
    return {"Y": Y, "samples": samples, "records": records}


def test_reference(Y, ends):
    """Small, exact, exhaustive validation. This is separate from the estimator."""
    limit = 2 * Y
    phi = list(range(limit + 1))
    squarefree = [True] * (limit + 1)
    for p in range(2, limit + 1):
        if phi[p] == p:
            for v in range(p, limit + 1, p):
                phi[v] -= phi[v] // p
            for v in range(p * p, limit + 1, p * p):
                squarefree[v] = False
    out = {}
    for y in ends:
        v_ref = c_ref = Fraction(0)
        for d in range(3, y // 4 + 1, 2):
            if not squarefree[d]:
                continue
            a, n = multipliers(y - Y, y, d)
            b, m = multipliers((y - Y) // 4, y // 4, d)
            for j in range(b, b + 2*m, 2):
                for h in range(b, b+2*m, 2):
                    e = d*j*h
                    v_ref += Fraction(phi[e],e)
                for h in range(a, a+2*n, 2):
                    e = d*j*h
                    c_ref += Fraction(phi[e],e)
        out[y] = (v_ref, c_ref)
    return out


def verify():
    assert build_table(32, 512, 18401, audit=True)["records"]
    output = []
    for Y, seed in [(32,2026121232), (256,2026121456), (2048,2026123248)]:
        table = build_table(Y, 32768, seed)
        samples = table["samples"]
        ends = list(range(Y+1,2*Y+1)) if Y == 32 else [Y+1, 5*Y//4, 3*Y//2, 7*Y//4, 2*Y]
        checks = []
        for y,(v,c) in test_reference(Y, ends).items():
            row = next(row for row in table["records"] if row[0] <= y <= row[1])
            ev, ec = Fraction(row[2],samples), Fraction(row[3],samples)
            l_fit = Fraction(row[4])
            l_opt = clipped_lambda(v,c)
            regret = (l_fit-l_opt) * ((l_fit+l_opt)*v - 2*c)
            assert regret >= 0
            checks.append({"y":y, "v":str(v), "c":str(c), "v_hat":str(ev),
                           "c_hat":str(ec), "regret_over_Y":float(regret/Y),
                           "max_moment_error_over_Y":float(max(abs(ev-v),abs(ec-c))/Y)})
        output.append({"Y":Y, "seed":seed, "samples":samples, "records":len(table["records"]),
                       "checks":checks})
    return {"dense_audit":{"Y":32,"samples":512,"seed":18401,"all_endpoints_match":True},
            "bands":output}


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--verify",action="store_true")
    arg.add_argument("--Y",type=int)
    arg.add_argument("--samples",type=int,default=32768)
    arg.add_argument("--seed",type=int)
    args=arg.parse_args()
    if args.verify:
        print(json.dumps(verify(),indent=2))
    elif args.Y:
        print(json.dumps(build_table(args.Y,args.samples,args.seed)))
    else:
        arg.error("choose --verify or --Y")
