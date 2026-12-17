"""Public integer resultant portfolio. Its only arithmetic input is n."""
import json
from itertools import combinations
from math import comb, gcd
import sys
from time import process_time


def times(s, a):
    return s*a[0], s*a[1]


def times_pair(a,b):
    return a[0]*b[0]+5*a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def power(a, k):
    x=(1,0)
    while k:
        if k&1:
            x=times_pair(x,a)
        a=times_pair(a,a)
        k//=2
    return x


def trace(c,k):
    # (c+sqrt(w))^(2k)+(c-sqrt(w))^(2k); the denominator is (c²-w)^k.
    terms=[times(2*comb(2*k,2*j)*c**(2*k-2*j), power((10,6),j)) for j in range(k+1)]
    num=tuple(map(sum,zip(*terms)))
    d=c**4-20*c*c-80
    return times_pair(num,power((c*c-10,6),k)),d**k


def value(k,c,d,table):
    up,dp=table[k,c]
    uq,dq=table[k,d]
    return (up[0]*dq-uq[0]*dp)**2-5*(up[1]*dq+uq[1]*dp)**2


def scan(n):
    start=process_time()
    primes=[i for i in range(3,252,2) if all(i%i0 for i0 in range(2,int(i**.5)+1))]
    done=0
    found={}
    table={(1,c):trace(c,1) for c in range(1,9)}
    for k in primes:
        table.update({(k,c):trace(c,k) for c in range(1,9)})
        for c,d in combinations(range(1,9),2):
            done+=1
            raw=value(k,c,d,table)
            one=value(1,c,d,table)
            assert one and raw%one==0
            for method,v in (("raw",raw),("divided",raw//one)):
                if method not in found and 1<(p:=gcd(v,n))<n:
                    found[method]=dict(p=str(p),k=k,c=c,d=d,ordinal=done,
                                       norm_bits=abs(v).bit_length(),cpu_seconds=process_time()-start)
            if len(found)==2:
                return dict(hits=found,comparisons_per_menu=done)
    return dict(hits=found,comparisons_per_menu=done)


if __name__=="__main__":
    print(json.dumps(scan(int(sys.argv[1]))))
