"""Companion exact rank tests. No external dependencies."""
from bisect import bisect_right
from functools import cache
from math import comb, gcd, isqrt, prod
import json
from check import divisors, factor

BASE = 9
PRIMES = (17,13,11)
M = BASE**3 * prod(PRIMES)


def weighted_prefix(length, stop, low, high):
    if stop == 1 << length:
        return sum(comb(length,k) for k in range(length+1) if low<=k<=high)
    ones = total = 0
    for pos in reversed(range(length)):
        if stop & (1 << pos):
            total += sum(comb(pos,k) for k in range(pos+1) if low<=ones+k<=high)
            ones += 1
    return total


@cache
def subrank(x, forbidden):
    ps = [p for p in PRIMES if forbidden%p]
    emax = 0 if forbidden%3 == 0 else 6
    size = len(ps)
    total = 0
    for layer in range(emax+2*size+1):
        low = max(0,(layer-emax+1)//2)
        high = min(size,layer//2)
        if low>high:
            continue
        lo, hi = 0, 1<<size
        while lo < hi:
            mask = (lo+hi)//2
            subset = [p for i,p in enumerate(ps) if mask & (1 << (size-i-1))]
            if 3**layer * prod(subset) <= x * BASE**len(subset):
                lo = mask+1
            else:
                hi = mask
        total += weighted_prefix(size,lo,low,high)
    return total


def main():
    assert all(p*BASE**(len(PRIMES)-i-2)>prod(PRIMES[i+1:])
               for i,p in enumerate(PRIMES[:-1]))
    assert prod(PRIMES)<4*BASE**len(PRIMES) and all(p>BASE for p in PRIMES)
    checks = minima = overlap_g = 0
    for v in (1,27,9*11,27*13*17,81*11*13*17):
        k = M*v
        reference = divisors(factor(k))
        vd = divisors(factor(v))
        overlap_g += sum(gcd(M,v//g)>1 for g in vd)
        def rank(x):
            return sum(subrank(x//g,v//g) for g in vd)
        for x in set(reference)|{x-1 for x in reference}|{0,2,3,k+29}:
            assert rank(x)==bisect_right(reference,x)
            checks += 1
        def search(index):
            lo, hi = 1,k
            while lo<hi:
                mid = (lo+hi)//2
                if rank(mid)>=index:
                    hi = mid
                else:
                    lo = mid+1
            return lo
        for n in (35,105,175):
            for c in divisors(factor(n)):
                b0 = isqrt(c*c*k//n)
                pos = rank(b0)
                picks = [search(j) for j in (pos,pos+1) if 0<j<=rank(k)]
                def twice_cutoff(b):
                    return n//c*b+c*(k//b)
                assert min(map(twice_cutoff,picks))==min(map(twice_cutoff,reference))
                minima += 1
    print(json.dumps({"checked_full_ranks":checks,"native_allocation_minima":minima,
                      "subpad_terms_with_overlap":overlap_g},indent=2,sort_keys=True))


if __name__=="__main__":
    main()
