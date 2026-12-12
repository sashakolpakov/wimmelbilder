"""Count scrambler fibers of the length-two coherent orbit; standard library only."""
import json
from collections import Counter, defaultdict
from functools import lru_cache
from math import gcd, prod


def audit(n, qp, targets):
    units = [u for u in range(1, n) if gcd(u, n) == 1]
    by_slope = defaultdict(Counter)
    gcd_weights = Counter()
    d1, d2 = targets

    @lru_cache(None)
    def slot(z, target):
        live = [(q, p) for q, p in qp if z % p != 0]
        # All fills on live components are free; at other components each is fixed.
        fills = prod(q - q // p for q, p in live)
        roots = [v for v in units if all((z * v * v - target) % q == 0 for q, _ in live)]
        return roots, fills

    @lru_cache(None)
    def tags(a, b):
        va, wa = slot(a, d1)
        vb, wb = slot(b, d2)
        hist = Counter()
        for x in va:
            for y in vb:
                m = x * x * pow(y, -1, n) % n
                hist[m] += wa * wb
                for q, p in qp:
                    if (a * b) % p:
                        assert (a * a * pow(b, -1, q) * m * m - d1*d1*pow(d2, -1,q)) % q == 0
        return hist

    for u in units:
        t1, t2 = u, u*u % n
        for c in range(n):
            a0, b0 = t1*(t1+c), t2*(t2+c)
            for d in range(n):
                a, b = (a0+d) % n, (b0+d) % n
                pair = gcd(a,n), gcd(b,n)
                fiber = tags(a,b)
                by_slope[u, pair].update(fiber)
                gcd_weights[pair] += sum(fiber.values())
    positive = [row for row in by_slope.values() if row]
    assert all(set(row)==set(units) and len(set(row.values()))==1 for row in positive)
    return dict(n=n, targets=targets, base_states=len(units)*n*n, parent_gcd_fibers=len(positive),
                unit_tag_checks=len(positive)*len(units),
                positive_gcd_patterns=sum(v>0 for v in gcd_weights.values()))


if __name__ == '__main__':
    cases=[(9,[(9,3)],(4,1)),(25,[(25,5)],(1,4)),(27,[(27,3)],(1,4)),
           (35,[(5,5),(7,7)],(4,9)),(45,[(9,3),(5,5)],(1,4))]
    print(json.dumps([audit(*case) for case in cases],indent=2,sort_keys=True))
