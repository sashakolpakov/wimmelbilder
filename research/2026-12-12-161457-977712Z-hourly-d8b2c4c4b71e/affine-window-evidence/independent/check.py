from collections import Counter
from math import isqrt, lcm
import json

def least_prime(n):
    return next((p for p in range(2, isqrt(n)+1) if n%p == 0), n)

def next_prime(n):
    candidate = n+1 if n%2==0 else n+2
    while least_prime(candidate)!=candidate:
        candidate += 2
    return candidate

def ceildiv(a,b):
    return -((-a)//b)

def check_windows(n):
    m=next_prime(256*n*n)
    p=least_prime(n)
    q=n//p
    s=(p-1)//2
    counts=Counter()
    cofactor=1
    for j in range(2,n.bit_length()+1):
        denom=8*n*(1<<j)
        lo=ceildiv(m*(8*n-1),denom)
        hi=ceildiv(m*(8*n+1),denom)
        assert 0<lo<hi<m
        assert abs((hi-lo)*denom-2*m)<denom
        counts['windows']+=1
        counts['addresses']+=hi-lo
        got=set()
        for A in range(lo,hi):
            for W in range(1-s,s-1):
                B=(q*A-2*q*W)%m
                got.add(int(2*B>=m))
                counts['address_offset_comparisons']+=1
        assert got=={(q>>(j-1))&1}
        cofactor+=got.pop()<<(j-1)
    assert cofactor==q and n%cofactor==0
    return counts

def check_forward(n,m):
    p=least_prime(n)
    q=n//p
    s=(p-1)//2
    # Both integer offsets are multiples of m. The full rank interval
    # contains q identical residue periods, so integrate one such period.
    H=lcm(m*(p-1),m*(p-3))
    native=Counter()
    for h in range(H):
        x=m*(p-1)*h//H % m
        y=m*(p-3)*h//H % m
        native[((3*x-y)%m,(n*(x-y))%m)]+=1
    model=Counter()
    for A in range(m):
        for i in range(s-1):
            for b in range(s):
                model[(A,(q*A-2*q*(i-b))%m)]+=1
    assert native.keys()==model.keys()
    assert all(native[x]*model.total()==model[x]*H for x in native)
    assert all(sum(val for (a,_),val in native.items() if a==A)*m==H for A in range(m))
    return H,len(native)

native_inputs=[25,35,49,77,121,125,143,175,245,343,385,1001,1225,1729]
rows=[dict(n=n,**check_windows(n)) for n in native_inputs]
totals={key:sum(row[key] for row in rows) for key in ('windows','addresses','address_offset_comparisons')}
forward=[(n,m,*check_forward(n,m)) for n,m in [(25,17),(35,23),(77,31),(121,37)]]
print(json.dumps(dict(window_rows=rows,totals=totals,forward_rows=forward),sort_keys=True,indent=2))
