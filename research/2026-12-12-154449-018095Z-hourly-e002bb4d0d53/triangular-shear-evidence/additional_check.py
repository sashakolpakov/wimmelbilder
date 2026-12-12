from collections import Counter
from fractions import Fraction as Q
from math import isqrt
import json

from check import direct


def next_prime(p):
    k = p + 1
    while any(k % u == 0 for u in range(2,isqrt(k) + 1)):
        k += 1
    return k


def reduce_pairs(real, m):
    bycell = Counter()
    for (a,b), mass in real.items():
        bycell[a % m,b % m] += mass
    return bycell


def accept(n,a,x):
    return x > 0 and all(n % j for j in range(2,min(n,(a*n-1)//x)+1))


def main():
    counts = Counter()
    for p in (5,7,11,13,17):
        s = (p-1)//2
        for q in (p,next_prime(p)):
            n = p*q
            real = direct(n,q)
            flags = [[accept(n,a,x) for x in range(n)] for a in (1,3,4)]
            assert all(flags[j] == [x >= a*q for x in range(n)] for j,a in enumerate((1,3,4)))
            r = Q(sum(flags[0]),n)
            h = Q(sum(a and not b for a,b in zip(flags[1],flags[2])),sum(flags[1]))
            assert 1/r == Q(p,p-1) and h == Q(1,p-3)
            counts["reciprocal_decisions"] += 3*n
            for m in range(isqrt(2*n)+1,isqrt(4*n)+1):
                bycell = reduce_pairs(real,m)
                for w in range(s-1):
                    want = Q(1,n-q)*(1-Q(w,s-1))
                    assert bycell[(n+w)%m,(n+w)%m] == want
                    assert (1-2*w*h)/r == n*want
                    var_centered = (1-r)/r**2*(1-2*w*h)**2 + (2-r)/r**2*4*w*w*h*(1-h)
                    second = (2-r)/r**2*(1-h+h*(1-2*w)**2)
                    assert var_centered == second-(n*want)**2
                    counts["center_and_variance_checks"] += 1
        for q in (p,101):
            real=direct(p*q,q)
            for m in range(1,s+1):
                if s%m and (s-1)%m:
                    continue
                bycell=reduce_pairs(real,m)
                for x in range(m):
                    for y in range(m):
                        assert abs(m*m*bycell[x,y]-1)<=Q(m,2*q)
                        counts["resonant_cells"]+=1
        n=p*p
        m=next_prime(p)
        M=n*m
        real=reduce_pairs(direct(M,M//p),m)
        wlaw=Counter((i-b)%m for i in range(s-1) for b in range(s))
        for x in range(m):
            for y in range(m):
                w=(x+s*(y-x)-M)%m
                assert real[x,y] == Q(wlaw[w],s*(s-1)*m)
                counts["padded_independent_cells"]+=1
    print(json.dumps(dict(counts),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
