"""Independent census of sampled directions for seeded monic quadratics, at pq."""
import itertools
import math
from collections import Counter
from fractions import Fraction

SIGNS = list(itertools.product((1, -1), repeat=3))

def for_prime(p, v):
    sites = 1, v % p, v*v % p
    assert len(set(sites)) == 3
    slope = (sites[2]-1)*pow(sites[1]-1,-1,p) %p
    constant = (sites[2]-1)*(sites[2]-sites[1]) %p
    cells = {s: [] for s in SIGNS}
    for a,b in itertools.product(range(p), repeat=2):
        y = tuple((t*t+a*t+b)%p for t in sites)
        if 0 in y:
            continue
        chars = tuple(1 if pow(x,(p-1)//2,p)==1 else -1 for x in y)
        cells[chars].append(y)
    blocks = {}
    for chars, rows in cells.items():
        assert rows
        seed = rows[0]
        co = (slope-1)*seed[0]%p, -slope*seed[1]%p, seed[2]
        assert sum(co)%p == constant
        masks_by_point = {}
        for j,s in enumerate(SIGNS):
            actual = Counter()
            for vec in itertools.product(range(p),repeat=3):
                norm = sum(a*x*x for a,x in zip(co,vec)) %p
                dot = sum(a*x*y for a,x,y in zip(co,s,vec)) %p
                if not dot or not norm:
                    continue
                t = -2*dot*pow(norm,-1,p)%p
                second = tuple((x+t*y)%p for x,y in zip(s,vec))
                if 0 in second:
                    continue
                actual[second] += 1
            assert set(actual.values()) == {p-1}
            for point in actual:
                masks_by_point[point] = masks_by_point.get(point,0)|(1<<j)
        assert len(masks_by_point)==8*len(rows)
        assert all(mask.bit_count()>=5 for mask in masks_by_point.values())
        counts = Counter(tuple(a*t*t%p for a,t in zip(seed,pt)) for pt in masks_by_point)
        assert set(counts) == set(rows) and set(counts.values()) == {8}
        blocks[chars] = Counter(masks_by_point.values())
    return blocks

def check(p,q,v):
    first, second = for_prime(p,v), for_prime(q,v)
    truths = 0
    instances = 0
    min_charts = 8
    for a,b,c in SIGNS:
        left, right = first[1,a,b],second[c,1,1]
        for m,count_m in left.items():
            for n,count_n in right.items():
                count = (m&n).bit_count()
                min_charts = min(min_charts,count)
                assert count >= 2
                truths += count_m*count_n
                instances += 1
    assert truths % 64 == 0
    raw_mass_per_coefficient=Fraction(64*(p-1)*(q-1),64*(p*q)**3)
    print(p,q,'V',v,'coefficient_pairs',truths//64,'chart-mask comparisons',instances,'min working',min_charts,'one-shot mass per allowed coefficient',raw_mass_per_coefficient)
if __name__ == '__main__':
    check(11,13,2)
    check(17,19,3)
