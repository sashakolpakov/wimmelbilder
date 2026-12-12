"""Finite receiver with bad cutoffs. Uses reference factors only inside the emulator."""
from bisect import bisect_right
from collections import Counter
from functools import lru_cache
from math import comb, gcd, isqrt, prod
from random import Random
import json

from flint import fmpz


def ceilroot(n):
    return isqrt(n-1)+1


def next_prime(n):
    n += 1
    while not fmpz(n).is_prime():
        n += 1
    return n


def divisors(factors):
    values = [1]
    for p,e in factors:
        values = [x*p**j for x in values for j in range(e+1)]
    return values


class Auxiliary:
    # Fixed finite rank fixture used in the exceptional-modulus note.
    base = 9
    marks = (19,13,11)

    def __init__(self, n, primes):
        s = 1
        while 3**s < 6*n:
            s += 2
        self.exp = 6+s
        self.primes = primes
        self.value = 3**self.exp*prod(self.marks)*prod(primes)
        self.total = (self.exp+1)*8
        ratios = []
        for mask in range(8):
            z = mask.bit_count()
            num = prod(p for i,p in enumerate(self.marks) if mask & (4 >> i))
            ratios.append((num,9**z,z))
        assert all(a*d < c*b for (a,b,_),(c,d,_) in zip(ratios,ratios[1:]))
        self.ratios = ratios

    def base_rank(self,x):
        if x < 1:
            return 0
        if x >= self.value//prod(self.primes):
            return self.total
        b = 0
        while 3**(b+1) <= x:
            b += 1
        full = sum(comb(3,z)*max(0,min(self.exp+1,b-1-2*z)) for z in range(4))
        partial = 0
        for layer in range(max(0,b-1),b+1):
            for num,den,z in self.ratios:
                if num*3**layer > x*den:
                    break
                partial += 0 <= layer-2*z <= self.exp
        return full+partial

    @lru_cache(maxsize=10000)
    def correction(self,w,j):
        lo = j-isqrt(j*j-w)
        hi = 2*j-lo
        return sum(self.base_rank(hi//d)-self.base_rank((lo-1)//d)
                   for d in (1,*self.primes,prod(self.primes)))


def terminal(n,w,primes,upper):
    bound = upper+isqrt(upper*upper-w)
    for r in primes:
        candidate = r*(bound//r)
        if candidate <= 0 or w % candidate:
            continue
        for operand in (candidate,w//candidate):
            d = gcd(n,operand)
            if 1 < d < n and n%d == 0:
                return d
    return None


def bounds(w,y):
    scale = y*y//(1000*ceilroot(w))
    high = [isqrt(w*(16+i)//16) for i in (1,2,3)]
    assert scale >= 1 and high[1] < high[2]
    return scale,high


def run_case(n,native,primes,y):
    aux = Auxiliary(n,primes)
    w = n*aux.value
    t, (j1,j2,j3) = bounds(w,y)
    facts = [*native,(3,aux.exp),*((p,1) for p in (*aux.marks,*primes))]
    assert prod(p**e for p,e in facts) == w
    jumps, useful = [],[]
    brackets = 0
    for d in divisors(facts):
        e = w//d
        if not d < e or d+e > 2*j3:
            continue
        idx = (d+e)//2
        jumps.append(idx)
        assert sum(d % r == 0 for r in primes) == 1
        assert sum(e % r == 0 for r in primes) == 1
        if not (1 < gcd(n,d) < n or 1 < gcd(n,e) < n):
            continue
        useful.append(idx)
        for part in (0,t//2,t-1):
            low = max(isqrt(w),idx-1-part)
            high = min(j3,low+t)
            assert low < idx <= high and high-low <= t
            bound = high+isqrt(high*high-w)
            assert 0 <= 4*(bound-e) < y
            assert terminal(n,w,primes,high)
            brackets += 1
    jumps.sort()
    useful.sort()
    assert useful and useful[0] <= j1
    first_bad = useful[0]-t//4
    last_bad = first_bad + t//2
    summary = Counter()
    widths = []
    median_count = 9*(10000*(1+w.bit_length())).bit_length() | 1
    for seed in range(128):
        rng = Random(4500003*n+seed)
        visited_bad = False
        def query(j):
            nonlocal visited_bad
            correct = 1+4*j-8*bisect_right(jumps,j)
            known = aux.correction(w,j)
            corrupted = 1+4*j-8*known
            summary['logical_calls'] += 1
            if first_bad <= j < last_bad:
                summary['bad_cutoff_calls'] += 1
                visited_bad = True
                median = corrupted
            else:
                vals = []
                for i in range(median_count):
                    raw = corrupted if rng.randrange(3)==0 else correct+(1 if i%2 else -1)
                    vals.append(raw)
                median = sorted(vals)[median_count//2]
                summary['failed_good_medians'] += abs(median-correct)>1
            summary['raw_calls'] += median_count
            # A median polluted on a bad cutoff may give any signed bit.
            return (1+4*j-median+4)//8 > known
        lo,hi = isqrt(w), rng.randint(j2,j3)
        assert query(hi)
        while hi-lo > t:
            step = (hi-lo+2)//3
            chosen = rng.randint(lo+step,hi-step)
            assert chosen*chosen >= w and chosen*chosen*16 <= 19*w
            if query(chosen):
                hi = chosen
            else:
                lo = chosen
        got = terminal(n,w,primes,hi)
        summary['verified_splits'] += got is not None
        assert got is None or 1<got<n and n%got==0
        summary['runs_touching_bad'] += visited_bad
        widths.append(hi-lo)
    return dict(n=n,w=str(w),t=t,pairs=len(jumps),revealing=len(useful),
                largest_terminal_width=max(widths),terminal_brackets=brackets,
                repetitions=median_count,**summary)


def test_first():
    y=2**16
    r=next_prime(y)
    while not fmpz(r+2).is_prime():
        r=next_prime(r)
    primes=(r,r+2)
    n=25
    w=n*prod(primes)
    j=5*(r+1)
    t,_=bounds(w,y)
    assert j==isqrt(w)+1 and j*j-w==25
    upper=isqrt(w)+t
    assert 4*(upper+isqrt(upper**2-w)-5*(r+2)) < y
    assert terminal(n,w,primes,upper)==5
    return dict(n=n,Y=y,prime_pair=primes,t=t,first_index=j,endpoint_excess=25,verified_factor=5)


def main():
    y=2**52
    pair=(next_prime(5*y//4),next_prime(7*y//4))
    cases=[(25,[(5,2)]),(35,[(5,1),(7,1)]),(49,[(7,2)]),(125,[(5,3)]),
           (175,[(5,2),(7,1)]),(391,[(17,1),(23,1)]),(1225,[(5,2),(7,2)])]
    rows=[run_case(n,f,pair,y) for n,f in cases]
    return dict(Y=y,prime_pair=pair,rows=rows,near_square=test_first())


if __name__=='__main__':
    print(json.dumps(main(),indent=2,sort_keys=True))
