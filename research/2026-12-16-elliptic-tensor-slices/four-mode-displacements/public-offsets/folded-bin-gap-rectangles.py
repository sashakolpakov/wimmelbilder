"""Build a rectangle cover for native changes from two unordered within-row gaps."""
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
from random import Random
import json


HERE = Path(__file__).parent


def rectangles(n, bins, delta, first_gap, second_gap):
    """Public cover. Each rectangle holds canonical residues of X and Y changes."""
    t = delta % n
    cover = set()
    for old, new in product({first_gap, -first_gap}, {second_gap, -second_gap}):
        center = (new - old) % bins
        for lift in range(-2, 3):
            # |D(2X-t) - n(center+lift*D)| < 2n, with 0 <= X < n.
            middle = n * (center + lift * bins) + bins * t
            lo = max(0, (middle - 2*n) // (2*bins) + 1)
            hi = min(n - 1, (middle + 2*n - 1) // (2*bins))
            for a, b, complement in ((lo, min(hi, t), t), (max(lo, t+1), hi, t+n)):
                if a <= b:
                    cover.add((a, b, complement-b, complement-a))
    return sorted(cover)


def gap(n, bins, x, y, common_shift, offsets):
    def label(value, offset):
        pos = bins * (Fraction(value, n) + offset + common_shift)
        return (pos.numerator // pos.denominator) % bins
    difference = (label(x, offsets[0]) - label(y, offsets[1])) % bins
    return min(difference, bins-difference)


def contains(cover, x, y):
    return any(a <= x <= b and c <= y <= d for a,b,c,d in cover)


def unordered_cover(cover):
    return {tuple(sorted(((a,b),(c,d)))) for a,b,c,d in cover}


def reset_mass(n, bins, t, x):
    """Exact inclusion probability when the two directed gaps are fresh Haar."""
    z = (2*x-t) % n
    center = bins*z//n
    allowed = set()
    for i in range(center-2,center+4):
        if abs(bins*z-i*n) < 2*n:
            allowed.update((i % bins, -i % bins))
    even = sum(k % 2 == 0 for k in allowed)
    odd = len(allowed)-even
    return Fraction(2*len(allowed),bins)-Fraction(2*(even**2+odd**2),bins**2)


def check_small():
    checks = 0
    for p, q, bins in ((3, 5, 4), (5, 7, 8), (7, 11, 8)):
        n = p*q
        rows = [(q*i, p*j) for i in range(p) for j in range(q)]
        for x,y in rows:
            t = (x+y) % n
            observed = sum(contains(rectangles(n,bins,t,min(u,bins-u),min(v,bins-v)),x,y)
                           for u,v in product(range(bins),repeat=2))
            assert Fraction(observed,bins**2) == reset_mass(n,bins,t,x)
        for offsets in [(Fraction(0), Fraction(0)), (Fraction(1,3), Fraction(5,13))]:
            for h0,h1 in [(Fraction(0),Fraction(0)),(Fraction(3,7),Fraction(-4,17))]:
                first = [gap(n,bins,x,y,h0,offsets) for x,y in rows]
                second = [gap(n,bins,x,y,h1,offsets) for x,y in rows]
                for i,(x0,y0) in enumerate(rows):
                    for j,(x1,y1) in enumerate(rows):
                        cov = rectangles(n,bins,x1+y1-x0-y0,first[i],second[j])
                        assert contains(cov,(x1-x0)%n,(y1-y0)%n)
                        assert all((b-a)*bins < 2*n and (d-c)*bins < 2*n for a,b,c,d in cov)
                        assert len(cov) <= 16 and len(unordered_cover(cov)) <= 8
                        checks += 1
    return checks


def named(case, ordinal):
    n = int(case['n'])
    p,q = sorted(map(int, case['grader_factors']))
    bins = 1 << (isqrt(n).bit_length()-1)
    rows = [(q*i,p*j) for i,j in case['source_rank_pairs'][:2]]
    t0,t1 = [x+y for x,y in rows]
    (x0,y0),(x1,y1) = rows
    target = ((x1-x0)%n,(y1-y0)%n)
    seed = 47206109 + ordinal
    rng = Random(seed)
    offsets = (Fraction(1,7),Fraction(2,13))
    common_shifts = (Fraction(3,17),Fraction(-4,19))

    def assess(pair):
        g0,g1 = [gap(n,bins,x,y,c,offsets) for (x,y),c in zip(pair,common_shifts)]
        cover = rectangles(n,bins,t1-t0,g0,g1)
        return cover,contains(cover,*target)

    cover, hit = assess(rows)
    assert hit
    null_hits = 0
    for _ in range(32):
        x = rng.randrange(max(0,t0-n+1),min(t0,n-1)+1)
        y = rng.randrange(max(0,t1-n+1),min(t1,n-1)+1)
        null_hits += assess([(x,t0-x),(y,t1-y)])[1]
    reset = reset_mass(n,bins,t1-t0,target[0])
    repetitions = 32
    rng = Random(58107240 + ordinal)
    repeat_hits = 0
    for _ in range(repetitions):
        fresh = [(q*rng.randrange(p), p*rng.randrange(q)) for _ in range(2)]
        # Both coordinate frames are allowed to share a change depending on the row.
        gaps = [gap(n,bins,x,y,Fraction(7*x+3*y,n),offsets) for x,y in fresh]
        (a,b),(c,d) = fresh
        cov = rectangles(n,bins,c+d-a-b,*gaps)
        repeat_hits += contains(cov,(c-a)%n,(d-b)%n)
    assert repeat_hits == repetitions
    return dict(input=case['name'], rectangles=len(cover), unordered_rectangles=len(unordered_cover(cover)),
                true_change_contained=hit,
                matched_null_trials=32, matched_null_hits=null_hits, seed=seed,
                native_coordinates_fixed_rotation_reset_probability=str(reset),
                native_coordinates_fixed_rotation_reset_probability_decimal=float(reset),
                new_ordinary_pairs=repetitions, new_common_jitter_hits=repeat_hits)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--grade-fixtures", type=Path)
    args = parser.parse_args()
    result = dict(exhaustive_small_pairs=check_small())
    if args.grade_fixtures:
        fixtures = json.loads(args.grade_fixtures.read_text())
        result["fixed_total_controls"] = [named(c,i) for i,c in enumerate(fixtures["cases"])]
    print(json.dumps(result, indent=2))
