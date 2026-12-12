"""Exact diagnostics. The grouped and parent-by-parent checks use different counting formulas."""
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
import json


def character(x, p):
    if x % p == 0:
        return 0
    return 1 if pow(x, (p - 1) // 2, p) == 1 else -1


def weight(x, signs, p):
    sign = character(x, p)
    if not sign:
        return 1
    return 2 ** len(signs) if all(v == sign for v in signs) else 0


def direct(p, signs):
    normal = equal = one = 0
    for u in range(1, p):
        blocks = {}
        for j, sign in enumerate(signs, 1):
            blocks.setdefault(pow(u, j, p), []).append(sign)
        tables = [[weight(x, row, p) for x in range(p)] for row in blocks.values()]
        total = F(prod(map(sum, tables)), p ** len(tables))
        normal += total
        if u == 1:
            equal += total
            one += total
        else:
            diagonal = sum(a * b for a, b in zip(tables[0], tables[1]))
            equal += F(diagonal * prod(map(sum, tables[2:])), p ** len(tables))
    return equal / normal, one / normal


def grouped(p, signs):
    k = len(signs)
    normal = equal = one = F(0)
    left = p - 1
    for d in range(1, k):
        if (p - 1) % d:
            continue
        count = sum(gcd(i, d) == 1 for i in range(1, d + 1))
        left -= count
        rows = [signs[j::d] for j in range(d)]
        slots = [1 + ((p - 1) * 2 ** (len(row) - 1) if min(row) == max(row) else 0)
                 for row in rows]
        term = F(count * prod(slots), p ** d)
        normal += term
        if d == 1:
            equal += term
            one += term
        else:
            a, b = (F(1, t) for t in slots[:2])
            diagonal = a * b
            if signs[0] == signs[1]:
                diagonal += (1 - a) * (1 - b) * F(2, p - 1)
            equal += term * diagonal
    normal += left
    same = signs[0] == signs[1]
    equal += F(left * (1 + (2 * (p - 1) if same else 0)), p * p)
    return equal / normal, one / normal


def diagnostic(factors, selected=None, pure=False):
    n = prod(factors)
    bases = sorted(set(factors))
    target = selected or min(bases)
    h = target.bit_length() - 1
    m = (n.bit_length() - 1).bit_length()
    assert h >= 2
    u = 1 if pure else next(x for x in range(2, n) if gcd(x, n) == 1 and
                            all(character(x, p) == (1 if p == target else -1) for p in bases))
    zero = []
    alpha = []
    for k in (h, h + 1):
        laws = [grouped(p, [character(u, p)] + [1] * (k - 1)) for p in bases]
        zero.append(1 - prod(1 - e for e, _ in laws))
        alpha.append(laws[bases.index(target)][1])
    def invert(probs):
        return (2 ** h) * (1 / probs[0] - 1 / probs[1])
    estimate = invert(zero)
    if not pure:
        assert abs(estimate - target) <= 10 * (h * h + n.bit_length())
    return dict(factors=factors, selected=target, mask=u, k=h, prescribed_mask_slots=m, zero=list(map(float, zero)),
                estimated=float(estimate), error=float(abs(estimate - target)),
                parent_only=float(invert(alpha)))


def run():
    checked = 0
    for p in (5, 7, 11):
        for k in range(2, 7):
            for signs in product((-1, 1), repeat=k):
                assert direct(p, signs) == grouped(p, signs)
                checked += 1
    fixtures = [(41, 43), (73, 79, 83), (257, 257, 263), (29, 29, 31, 31, 37),
                (1009, 1013), (65537, 65539)]
    estimates = []
    for f in fixtures:
        estimates.append(diagnostic(f))
    estimates.extend([diagnostic(fixtures[0], 43), diagnostic(fixtures[0], pure=True)])
    m = (prod(fixtures[1]).bit_length() - 1).bit_length()
    mask = (1 << m) - 1
    total = 1 << (3*m)
    favorable = sum((v & mask) == 0 and ((v >> m) & mask) != 0 and (v >> (2*m)) != 0
                    for v in range(total))
    expected = F(1, 2 ** m) * (1 - F(1, 2 ** m)) ** 2
    assert F(favorable, total) == expected
    ring = []
    for signs in product((-1, 1), repeat=2):
        mass = eq = 0
        for u in range(1, 25):
            if u % 5 == 0:
                continue
            for a, b in product(range(25), repeat=2):
                x, y = ((v*v+a*v+b) % 25 for v in (u, u*u))
                w = weight(x, signs[:1], 5)*weight(y, signs[1:], 5)
                mass += w
                eq += w*((x-y)%5 == 0)
        assert F(eq, mass) == grouped(5, signs)[0]
        ring.append(str(F(eq, mass)))
    return dict(field_words_checked=checked, tagged_estimates=estimates,
                sign_masks=dict(favorable=favorable,total=total,probability=str(expected)),
                mod25_equalities=ring)


if __name__ == '__main__':
    print(json.dumps(run(), sort_keys=True, indent=2))
