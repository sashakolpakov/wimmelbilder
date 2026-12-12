"""Exact raw-bin and shared zero-ticket controls."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod
import json


def roots(x,p):
    return sum(z*z%p==x%p for z in range(p))


def prime_pair(p,q):
    n=p*q
    local=windows=progressions=0
    worst=F(0)
    for u in range(2,q):
        curve=defaultdict(Counter)
        for A,B in product(range(q),repeat=2):
            S=(u*u+A*u+B)%q
            W=(u**4+A*u*u+B)%q
            Y=(1+A+B)%q
            if not roots(S,q):
                continue
            pos=roots(W,q)
            neg=2-pos  # also gives 1 for a zero fill
            curve['equal',S][Y]+=pos
            curve['plant',S][Y]+=pos+neg
        for (law,S),raw in curve.items():
            den=sum(raw.values())
            direct=[F(raw[y],den) for y in range(q)]
            c=(1-u)*(1-u*u)
            proj=Counter((c+((1+u)*S-v)*pow(u,-1,q))%q
                         for z in range(q) for v in [z*z if law=='equal' else z])
            assert direct==[F(proj[y],q) for y in range(q)]
            local+=1
            if law=='equal':
                for m in range(q+1):
                    av=sum((sum(direct[(s+p*j)%q] for j in range(m))-F(m,q))**2
                           for s in range(q))/q
                    expect=F(q*m-m*m,q**3)
                    worst=max(worst,abs(expect-av))
                    assert av==expect
                    windows+=1
            for J in (2,3,5):
                for l in range(J):
                    lo,hi=l*n//J,(l+1)*n//J
                    for z in range(p):
                        direct_crt=sum(direct[y%q] for y in range(lo,hi) if y%p==z)
                        first=lo+(z-lo)%p
                        count=len(range(first,hi,p))
                        via_progression=sum(direct[(first+p*i)%q] for i in range(count))
                        assert direct_crt==via_progression
                        if law=='plant':
                            assert direct_crt==F(count,q)
                            assert abs(direct_crt-F(hi-lo,n))<=F(1,q)
                        progressions+=1
    return {'p':p,'q':q,'field_laws':local,'variance_checks':windows,
            'progression_checks':progressions,'maximum_variance_error':str(worst)}


def tickets(n,primes):
    h=2
    def local(p):
        beta=F((p-2)*p**h,(p-2)*p**h+(2*p-1)**h)
        output=Counter()
        for proposed in product((0,1),repeat=h):
            prop=prod(F(1,p) if s else 1-F(1,p) for s in proposed)
            for generic,weight in ((1,beta),(0,1-beta)):
                keep=F(1) if generic else F(p,2*p-1)
                for flags in product((0,1),repeat=h):
                    prob=prod((keep if f else 1-keep) if s else int(not f)
                              for s,f in zip(proposed,flags))
                    output[flags]+=prop*weight*prob
        for flags,mass in output.items():
            target=F(0)
            for prob,z in ((beta,F(1,p)),(1-beta,F(1,2*p-1))):
                target+=prob*prod(z if f else 1-z for f in flags)
            assert target==mass
        return output
    native=[local(p) for p in primes]
    assert sum(prod(x) for x in product(*(v.values() for v in native)))==1
    return {'modulus':n,'joint_field_masks':4**len(primes)}


print(json.dumps({'pairs':[prime_pair(*v) for v in ((5,7),(7,5),(11,13))],
                  'zero_tickets':[tickets(n,p) for n,p in ((9,[3]),(25,[5]),(45,[3,5]))]},
                 sort_keys=True,indent=2))
