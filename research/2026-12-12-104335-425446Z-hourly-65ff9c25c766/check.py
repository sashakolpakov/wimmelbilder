"""Whole posterior law by direct coefficient counting and integer convolutions."""
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, prod
import json


def sign(x, p):
    symbol = pow(x % p, (p - 1) // 2, p)
    return -1 if symbol == p - 1 else symbol


def combine(left, right, q, multiplicative):
    counts = [0] * q
    for i, u in enumerate(left):
        if u:
            for j, v in enumerate(right):
                if v:
                    k = (i * j if multiplicative else i + j) % q
                    counts[k] += u * v
    return counts


def repetition(counts, count, multiplicative):
    q = len(counts)
    agg = [0] * q
    agg[int(multiplicative)] = 1
    while count:
        if count % 2:
            agg = combine(agg, counts, q, multiplicative)
        count //= 2
        if count:
            counts = combine(counts, counts, q, multiplicative)
    return agg


@cache
def local(p, a, tag, b, m):
    q = p**a
    group = [u for u in range(q) if gcd(u, q) == 1]
    target = next(x for x in group if sign(x, p) == tag)
    totals = [0] * q
    fiber_tests = 0
    collapsed = 0
    for u in group:
        counts = [0] * q
        for A, B in product(range(q), repeat=2):
            s = u * u + A * u + B
            w = u**4 + A * u**2 + B
            delta = (s - (1 + A + B)) % q
            counts[delta] += (1 + sign(s, p)) * (1 + sign(target * w, p))
        mass = sum(counts)
        block = repetition(counts, b, True)
        if u % p != 1:
            d = (u - 1) * (1 - u**2) % p
            for v, number in enumerate(counts):
                numerator = p + tag * (p * int(v % p == d) - 1)
                assert number * (p*q) == mass * numerator
                fiber_tests += 1
        else:
            assert block[0] == mass**b
            collapsed += 1
        bank = repetition(block, m, False)
        assert sum(bank) == mass**(b*m)
        totals = [x + y for x, y in zip(totals, bank)]
    denom = sum(totals)
    ideal = [Fraction(1,q)] * q if tag < 0 else [int(i == 0) for i in range(q)]
    l1 = sum(abs(Fraction(x,denom) - y) for x,y in zip(totals,ideal))
    return Fraction(totals[0],denom), l1, len(group) * q*q, fiber_tests, collapsed


def panel(powers):
    n = prod(p**a for p,a in powers)
    b = max(a for p,a in powers)
    out = []
    for tags in product([-1,1], repeat=len(powers)):
        data = [local(p,a,t,b,48) for (p,a),t in zip(powers,tags)]
        minus = prod(p**a for (p,a),t in zip(powers,tags) if t < 0)
        trace = n * prod(row[0] for row in data)
        error = abs(trace - n//minus)
        bound = n * sum(row[1] for row in data)
        assert error <= bound < Fraction(1,16)
        assert round(trace) == n//minus
        out.append(dict(signs=tags, divisor=minus, rounded_trace=round(trace),
                        full_trace_error="%.6e" % float(error),
                        simultaneous_prefix_bound="%.6e" % float(bound)))
    return dict(n=n, block_size=b, blocks=48, cases=out)


panels = [((3,3),), ((3,2),(5,1)), ((5,2),(7,1)),
          ((3,1),(5,1),(7,1)), ((5,1),(7,2))]
results = [panel(powers) for powers in panels]
local_calls = {(p,a,t,max(x[1] for x in powers),48)
               for powers in panels for p,a in powers for t in (-1,1)}
local_data = [local(*x) for x in local_calls]
print(json.dumps(dict(panels=results, distinct_local_laws=len(local_data),
                      literal_parent_coefficient_states=sum(x[2] for x in local_data),
                      generic_fiber_checks=sum(x[3] for x in local_data),
                      coincident_block_checks=sum(x[4] for x in local_data),
                      global_sign_panels=sum(len(x["cases"]) for x in results)),
                 indent=2, sort_keys=True))
