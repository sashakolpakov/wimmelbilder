"""Exact enumeration for the seeded-quadric protocol; standard library only."""
from collections import Counter, defaultdict
from itertools import product
import json

SIGNS = tuple(product((-1, 1), repeat=3))
SITES = (1, 2, 4)


def field_data(p):
    by_sign = defaultdict(list)
    squares = {i * i % p for i in range(1, p)}
    for A, B in product(range(p), repeat=2):
        value = tuple((t * t + A * t + B) % p for t in SITES)
        if 0 not in value:
            signs = tuple(1 if v in squares else -1 for v in value)
            by_sign[signs].append(((A, B), value))
    return by_sign


def charts(p, cell):
    """Return coefficient label and eight direction counts at each unit point."""
    seed = cell[0][1]
    # For nodes 1,2,4 we have y2=-2y0+3y1+6.
    weights = (2 * seed[0], -3 * seed[1], seed[2])
    labels = {value: pair for pair, value in cell}
    by_root = {}
    for x in product(range(1, p), repeat=3):
        values = tuple(w * u * u % p for w, u in zip(seed, x))
        label = labels.get(values)
        if label is not None:
            by_root[x] = (label, [0] * 8)
    assert Counter(label for label, _ in by_root.values()) == {pair: 8 for pair, _ in cell}
    for v in product(range(p), repeat=3):
        Q = sum(c * a * a for c, a in zip(weights, v)) % p
        if not Q:
            continue
        dual = [w * a for w, a in zip(weights, v)]
        inverse = pow(Q, -1, p)
        for i, s in enumerate(SIGNS):
            B = sum(a * b for a, b in zip(s, dual)) % p
            if B:
                x = tuple((b - 2 * B * inverse * c) % p for b, c in zip(s, v))
                if all(x):
                    by_root[x][1][i] += 1
    for x, (_, counts) in by_root.items():
        for s, count in zip(SIGNS, counts):
            good = (sum(w * a * b for w, a, b in zip(weights, s, x)) - 6) % p
            assert count == (p - 1 if good else 0)
        assert counts.count(0) <= 3
    return by_root


def fixture(p, q):
    dp, dq = field_data(p), field_data(q)
    bp = {s: charts(p, rows) for s, rows in dp.items() if s[0] == 1}
    bq = {s: charts(q, rows) for s, rows in dq.items() if s[1:] == (1, 1)}
    accepted = Counter()
    coverage = Counter()
    cell_sizes = []
    for w in SIGNS:
        left, right = (1, w[1], w[2]), (w[0], 1, 1)
        cell_sizes.append(len(dp[left]) * len(dq[right]))
        for (a, u), (b, v) in product(bp[left].values(), bq[right].values()):
            counts = [i * j for i, j in zip(u, v)]
            valid = len(counts) - counts.count(0)
            assert valid >= 2
            assert sum(counts) == valid * (p - 1) * (q - 1)
            coverage[valid] += 1
            accepted[a, b] += 1
    want = {(a,b) for s, aa in dp.items() if s[0] == 1
            for t, bb in dq.items() if t[1:] == (1,1)
            for a, _ in aa for b, _ in bb}
    assert accepted == {pair: 64 for pair in want}
    return {'collapsed': p, 'noncollapsed': q, 'eligible_coefficients': len(want),
            'cell_sizes': cell_sizes, 'crt_unit_root_triples': sum(coverage.values()),
            'chart_coverage': dict(sorted(coverage.items()))}


if __name__ == '__main__':
    print(json.dumps([fixture(13,17), fixture(17,13)], indent=2, sort_keys=True))
