"""Compare literal witness-count differences with integer boundary tests."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
import json


def witness_count(w, t):
    return sum(w % d == 0 and d < w // d and d + w // d <= 2 * t
               for d in range(1, isqrt(w) + 1, 2))


def native_powers(n):
    powers = []
    p = 3
    while p * p <= n:
        power = 1
        while n % p == 0:
            n //= p
            power *= p
        if power > 1:
            powers.append(power)
        p += 2
    return powers + ([n] if n > 1 else [])


def finite_differences():
    counts = Counter()
    for t in range(16, 221):
        low = (200*t*t+200)//201
        lower_band = low-low//256-1
        by_end = {}
        for d in range(1, t+1, 2):
            for e in range(d+2, 2*t-d+1, 2):
                w = d*e
                if w >= lower_band and isqrt(w)**2 != w:
                    by_end[w] = True
        for w in range(low+(low%2==0), t*t+1, 2):
            if isqrt(w)**2 == w:
                continue
            old, new = witness_count(w,t-1), witness_count(w,t)
            z = isqrt(t*t-w)
            admitted = z*z == t*t-w and 0<z<t and (t-z)%2 == 1
            assert new-old == admitted
            counts['witness_differences'] += 1
            counts['new_witness'] += admitted
            counts['already_positive_with_new_witness'] += admitted and old > 0
            W = w-w//256
            for M in (1,3,5):
                if gcd(w,M) != 1 or W >= w-1:
                    continue
                x = W+(w-W)%M
                left = sum(z in by_end for z in range(x,w,M))
                right = sum(z in by_end for z in range(x,w+1,M))
                assert right-left == (new>0)
                counts['endpoint_differences'] += 1
    return dict(counts)


def family(b):
    t = 2*b*2**(b.bit_length()**2)
    h = t*t//128
    lower = 1+isqrt(h-h//2-1)
    upper = isqrt(h)
    powers = native_powers(b)
    assert prod(powers)==b
    roots = [r for r in range(1,2*b,2) if r*r%b==1]
    signs = {tuple(1 if r%p==1 else -1 for p in powers) for r in roots}
    assert len(roots)==len(signs)==2**len(powers)
    totals, hits = [], 0
    for r in roots:
        num = (upper-r)//(2*b)-(lower-1-r)//(2*b)
        divisor = prod(q for q in powers if r%q==1)
        assert gcd(r-1,b)==divisor
        totals.append(num)
        if 1<divisor<b:
            hits += num
    assert max(totals)-min(totals)<=1
    success = Fraction(hits,sum(totals))
    ideal = 1-Fraction(2,len(roots))
    assert abs(success-ideal)<=Fraction(2*b,upper-lower+1-2*b)
    return dict(b=b,native_powers=powers,roots=len(roots),total=sum(totals),
                splitting=hits,success=[success.numerator,success.denominator])


def coexistence():
    rows = []
    for m in (31,35,39):
        w = m*(m+2)*(m+4)*(m+6)
        t = m*m+6*m+6
        old, new = witness_count(w,t-1), witness_count(w,t)
        assert 200*t*t <= 201*w and new == old+1 and old > 0
        rows.append(dict(m=m,w=w,t=t,old=old,new=new))
    return rows


if __name__=='__main__':
    print(json.dumps(dict(protocol=sha256(Path(__file__).with_name('protocol.md').read_bytes()).hexdigest(),
                          differences=finite_differences(), coexistence=coexistence(),
                          boundary=[family(b) for b in (15,21,35,45,63,105,165,315,385)]),
                     indent=2,sort_keys=True))
