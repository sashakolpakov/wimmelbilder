"""Exhaust every declared center and both gap parameters via a segmented 3 mod 8 sieve."""
import json
from hashlib import sha256
from math import isqrt, gcd
from pathlib import Path
from subprocess import SubprocessError

import numpy as np
from sympy import primerange, isprime, jacobi_symbol
from actual_prime_rectangles import ordinary_points, OUTCOMES, NATIVE


ROOT = Path(__file__).resolve().parent
LENGTH = 1 << 20


def sieve(first,last):
    assert first%8==last%8==3
    prime = np.ones((last-first)//8 + 1, dtype=np.bool_)
    for p in map(int,primerange(3,isqrt(last)+1)):
        assert first>p
        start=(-first*pow(8,-1,p))%p
        prime[start::p]=False
    return prime


def panel(n):
    top=131072*n; bottom=top//2
    first=bottom+1+(3-(bottom+1))%8
    maxh=72*4**2
    base=first-maxh
    prime=sieve(base,first+8*(LENGTH-1)+maxh+144*n*3**2)
    record=[]; counts=[0]*len(OUTCOMES)
    for s in range(1,5):
        h=72*s*s
        for v in range(1,4):
            V=144*n*v*v
            shifts=[-h,0,h,V-h,V,V+h]
            lower=max(0,(bottom+1-first+h+7)//8)
            upper=min(LENGTH,(top-first-V-h)//8+1)
            assert lower<=upper
            counts[0]+=LENGTH-(upper-lower)
            good=np.ones(upper-lower,dtype=np.bool_)
            total=upper-lower
            for i,delta in enumerate(shifts):
                a=(first+delta-base)//8
                good &= prime[a+lower:a+upper]
                remain=int(good.sum())
                counts[i+1]+=total-remain
                total=remain
            for j in np.flatnonzero(good):
                b=first+8*(int(j)+lower)
                cells=[b+x for x in shifts]
                assert all(isprime(z) and bottom<z<=top and z%8==3 and gcd(z,n)==1 for z in cells)
                colors=[int(jacobi_symbol(n,z)) for z in cells]
                assert colors[:3]==colors[3:]
                item={"b":b,"s":s,"v":v,"primes":cells,"colors":colors}
                if len(set(colors))>1:
                    outcome=7
                else:
                    try:points=ordinary_points(n,cells,colors[0])
                    except (SubprocessError,ValueError) as e:
                        outcome=10;item["error"]=str(e)
                    else:
                        outcome=9 if any(1<g<n for w in points for g in w["native_gcds"]) else 8
                        item["channels"]=points
                counts[outcome]+=1;item["outcome"]=OUTCOMES[outcome];record.append(item)
    assert sum(counts)==LENGTH*12
    return dict(N=n,proposals=sum(counts),counts=dict(zip(OUTCOMES,counts)),six_prime_rectangles=record)


if __name__=="__main__":
    sha=lambda filename:sha256((ROOT/filename).read_bytes()).hexdigest()
    result={"protocol_sha256":sha("exhaustive_protocol.txt"),"source_sha256":sha("exhaustive_prime_rectangles.py"),
            "companion_sha256":sha("actual_prime_rectangles.py"),"panels":[panel(n) for n in NATIVE]}
    (ROOT/"exhaustive_results.json").write_text(json.dumps(result,indent=2)+"\n")
    for p in result["panels"]: print(p["N"],p["counts"])
