"""Exact finite checks; run with python3 -B check.py."""
from bisect import bisect_right
from collections import Counter
from itertools import combinations
from math import gcd, isqrt
import json


def ceildiv(a, b):
    return -(-a // b)


def divisors(n):
    pairs = [(d, n // d) for d in range(1, isqrt(n) + 1) if n % d == 0]
    return sorted({u for pair in pairs for u in pair})


def factor_divisors(powers):
    ds = [1]
    for p, a in powers:
        ds = [d * p**i for d in ds for i in range(a + 1)]
    return sorted(ds)


def local_divisors(r, lo, hi, counts):
    lo = max(lo, 1)
    hi = min(hi, r)
    while lo <= hi:
        band = lo.bit_length() - 1
        upper = min(hi, 2 ** (band + 1) - 1)
        stride = 2 ** (band**2 // r.bit_length())
        for start in range(lo, upper + 1, stride):
            counts['clipped_blocks'] += 1
            yield from (x for x in range(start, min(upper + 1, start + stride))
                        if r % x == 0)
        lo = upper + 1


def jump_list(w, j, gs, b, counts):
    top = isqrt(w)
    if j*j < w:
        return []
    lower = j - isqrt(j*j - w)
    hits = []
    for g in gs:
        for x in local_divisors(w // b, ceildiv(lower, g), top // g, counts):
            if gcd(x, b // g) == 1:
                u = g*x
                hits.append((u + w // u) // 2)
            else:
                counts['removed_by_overlap_guard'] += 1
    assert len(set(hits)) == len(hits)
    return sorted(hits)


def direct_mean(w, j):
    classes = Counter()
    for i in range(-j, j+1):
        classes[i*i % w] += -1 if i % 2 else 1
    return sum(v*v for v in classes.values())


def small():
    stats = Counter()
    for w in range(3, 400, 2):
        if isqrt(w)**2 == w:
            continue
        top = isqrt(2*w-1)
        actual = [direct_mean(w, j) for j in range(top+1)]
        ds = divisors(w)
        stats['moduli'] += 1
        for b in ds:
            hits = jump_list(w, top, divisors(b), b, stats)
            stats['known_factor_choices'] += 1
            stats['overlapping_choices'] += int(gcd(w//b, b)>1)
            stats['jump_cutoffs'] += len(hits)
            for j, value in enumerate(actual):
                assert value == 1+4*j-8*bisect_right(hits, j)
                stats['mean_comparisons'] += 1
    return stats


def large():
    cases = [(3,251,[(7,1),(11,1)]),(3,250,[(3,1),(7,1),(11,1)]),
             (5,173,[(3,1),(7,1),(11,1)]),(3,251,[])]
    rows = []
    for p, a, residual in cases:
        b = p**a
        rs = factor_divisors(residual)
        w = b * rs[-1]
        gs = [p**i for i in range(a+1)]
        full = dict(residual)
        full[p] = full.get(p,0)+a
        all_ds = factor_divisors(full.items())
        top = isqrt(2*w-1)
        stats = Counter()
        hits = jump_list(w, top, gs, b, stats)
        pairs = sorted((d+w//d)//2 for d in all_ds if d*d<w)
        assert hits == pairs[:bisect_right(pairs, top)]
        js = {isqrt(w),isqrt(w)+1,top,0}
        js.update(j+shift for j in hits for shift in (0,-1))
        for j in js:
            assert 1+4*j-8*bisect_right(hits,j) == 1+4*j-8*bisect_right(pairs,j)
        rows.append(dict(bits=w.bit_length(), jumps=len(hits), cutoffs=len(js), **stats))
    return rows


def native_interval(w, j, prime):
    if j*j < w:
        return (1,0)
    s = isqrt(j*j-w)
    return ceildiv(j-s,prime),(j+s)//prime


def strip_jumps(w0, a, b, old, new, ds):
    lo, hi = new
    lold, hold = old
    if lold > hold:
        return sorted((a*x+b*(w0//x))//2 for x in ds if lo <= x <= hi)
    return sorted((a*x+b*(w0//x))//2 for x in ds
                  if lo<=x<=lold-1 or hold+1<=x<=hi)


def auxiliary():
    stats = Counter()
    for w0 in (15,35,63,77,99,225,323):
        ds = divisors(w0)
        records = []
        for a,b in combinations((1009,1013,1031,1061),2):
            w = w0*a*b
            top = isqrt(2*w-1)
            assert a*b>top+isqrt(top*top-w)
            dlist = [x*t for x in ds for t in (1,a,b,a*b)]
            jumps = sorted((d+w//d)//2 for d in dlist if d*d<w and d+w//d<=2*top)
            lo,hi = native_interval(w,top,a)
            records.append((a,b,w,top,lo,hi,jumps))
        # One table for the entire auxiliary family.
        left = min(row[4] for row in records)
        right = max(row[5] for row in records)
        known = list(local_divisors(w0,left,right,stats))
        stats['combined_native_tables'] += 1
        for a,b,w,top,lo,hi,jumps in records:
            base = isqrt(w)
            for j in range(base,top+1):
                l,h = native_interval(w,j,a)
                assert sum(l<=x<=h for x in known) == bisect_right(jumps,j)
                stats['auxiliary_rank_comparisons'] += 1
            js = {base,top}
            power = 1
            while base+power < top:
                js.add(base+power)
                power *= 2
            js.update(j-shift for j in jumps for shift in (0,1))
            js = sorted(js)
            for i,j in combinations(js,2):
                old = native_interval(w,i,a)
                new = native_interval(w,j,a)
                added = strip_jumps(w0,a,b,old,new,known)
                assert added == [t for t in jumps if i<t<=j]
                stats['nested_strip_checks'] += 1
        a,b = 1000003,1000033
        assert a in divisors(a) and len(divisors(a)) == len(divisors(b)) == 2
        w = w0*a*b
        top = isqrt(2*w-1)
        T = 10**12//(1000*(isqrt(w)+1))
        assert T>1
        for x in ds:
            first,second = a*x,b*(w0//x)
            j = (first+second)//2
            if j>top:
                continue
            for width in (0,T//2,T-1):
                u = min(top,j+width)
                upper = u+isqrt(u*u-w)
                larger = max(first,second)
                assert larger in {upper//a*a, upper//b*b}
                assert w//larger == min(first,second) and w%larger==0
                stats['last_multiple_brackets'] += 1
    return stats


if __name__ == '__main__':
    print(json.dumps(dict(small=small(),large=large(),auxiliary=auxiliary()),
                     indent=2,sort_keys=True))
