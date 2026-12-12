"""Finite discussion check. Direct quadratic ring products use the archived FLINT backend."""
from collections import Counter, defaultdict
from itertools import product
from math import gcd
from pathlib import Path
from random import Random
import json
import sys

from product import QuadraticPolynomials, Work, ONE, mul, power


def rectangles(left,right):
    left,right=set(left),set(right)
    if not left or not right:
        return
    keys=sorted(left | right)
    if len(keys)==1:
        return
    pivot=keys[len(keys)//2]
    l0,l1={x for x in left if x<pivot},{x for x in left if x>=pivot}
    r0,r1={x for x in right if x<pivot},{x for x in right if x>=pivot}
    if l0 and r1: yield sorted(l0),sorted(r1)
    if l1 and r0: yield sorted(l1),sorted(r0)
    yield from rectangles(l0,r0)
    yield from rectangles(l1,r1)


def group_keys(vectors):
    groups=defaultdict(set)
    for s,t in vectors:
        groups[s+t].add(s)
    return groups


def draw(n,a,torus,rng):
    while True:
        if not torus:
            z=rng.randrange(n)
            if gcd(z,n)==1: return z,0
            continue
        x,y=rng.randrange(n),rng.randrange(n)
        norm=(x*x-a*y*y)%n
        if gcd(norm,n)==1:
            inv=pow(norm,-1,n)
            return ((x*x+a*y*y)*inv)%n, (2*x*y*inv)%n


def expz(z,k,n,a):
    if k<0:
        x,y=z
        inv=pow((x*x-a*y*y)%n,-1,n)
        z=(x*inv%n,-y*inv%n)
        k=-k
    return power(z,k,n,a)


def ladder(n,a,torus,k,rng):
    k=abs(k)
    assert k
    odd=k//(k&-k)
    x=expz(draw(n,a,torus,rng),odd,n,a)
    for _ in range((k&-k).bit_length()):
        g=gcd(n,x[0]-1,x[1])
        if 1<g<n: return g
        x=mul(x,x,n,a)
    return None


def sampler_trial(n,a,left,right,rng,stats):
    l,r=group_keys(left),group_keys(right)
    ring=QuadraticPolynomials(n,a,Work())
    for torus, cohorts in [(False,[(l,r)]),(True,[(l[e],r[e]) for e in sorted(l.keys() & r.keys())])]:
        z=draw(n,a,torus,rng)
        coords={}
        def value(e):
            if e not in coords: coords[e]=expz(z,e,n,a)
            return coords[e]
        for lc,rc in cohorts:
            for ls,rs in rectangles(lc,rc):
                polys=[ring.make([(-value(u)[0],-value(u)[1]),ONE]) for u in ls]
                while len(polys)>1:
                    polys=[ring.mul(polys[i],polys[i+1]) if i+1<len(polys) else polys[i] for i in range(0,len(polys),2)]
                vals=ring.multipoint(polys[0],[value(v) for v in rs])
                for v,(x,y) in zip(rs,vals):
                    g=gcd(n,x*x-a*y*y)
                    if g==1: continue
                    if g<n:
                        stats["proper_block"]+=1
                        return g
                    # One rectangle at one v: scanning its left half costs O(list size).
                    for u in ls:
                        x,y=(j-k for j,k in zip(value(v),value(u)))
                        g=gcd(n,x*x-a*y*y)
                        if g==1: continue
                        if g<n:
                            stats["proper_leaf"]+=1
                            return g
                        stats["whole_torus" if torus else "whole_scalar"]+=1
                        return ladder(n,a,torus,u-v,rng)
                    raise AssertionError("positive block without a positive leaf")
    return None


def factors(n):
    return [p for p in range(2,n+1) if n%p==0 and all(p%i for i in range(2,int(p**.5)+1))]


def native(p,a,s,t):
    if (s,t)==(0,0): return False
    if pow(a,(p-1)//2,p)==1: return s%(p-1)==t%(p-1)==0
    return (s+p*t)%(p*p-1)==0


def check_rectangles(left,right):
    seen=Counter((u,v) for l,r in rectangles(left,right) for u in l for v in r)
    assert seen==Counter((u,v) for u in set(left) for v in set(right) if u!=v)
    return len(seen)


def run():
    rng=Random(313739)
    fixtures=[("scalar_full",77,[(30,0)]*2+[(0,0)],[(0,0)]*2),
              ("anti_full",77,[(12,-12)]*2+[(0,0)],[(0,0)]*2),
              ("scalar_one",77,[(6,0)]*2+[(0,0)],[(0,0)]*2),
              ("anti_one",77,[(6,-6)]*2+[(0,0)],[(0,0)]*2),
              ("identical",77,[(4,9)]*3,[(4,9)]*4)]
    for n in (35,77,143,175,455):
        for i in range(12):
            left=[(rng.randrange(-12,13),rng.randrange(-12,13)) for _ in range(8)]
            right=[(rng.randrange(-12,13),rng.randrange(-12,13)) for _ in range(8)]
            x,y=left[0]
            right[-2:]=[left[-1],(x+1,y-1)]
            fixtures.append((f"random_{n}_{i}",n,left,right))
    total=Counter()
    cases={}
    for i,(label,n,left,right) in enumerate(fixtures):
        a=2
        tape=Random(99213+i)
        stats=Counter()
        factor=None
        for _ in range(40):
            factor=sampler_trial(n,a,left,right,tape,stats)
            if factor: break
        if factor: assert 1<factor<n and n%factor==0
        genuine=any(native(p,a,s-u,t-v) for p in factors(n) for s,t in left for u,v in right)
        assert not genuine or factor
        if label=="identical": assert factor is None
        if label.endswith("_full"): assert stats['whole_torus' if label.startswith('anti') else 'whole_scalar'] and factor
        lg,rg=group_keys(left),group_keys(right)
        total['distinct_projected_pairs']+=check_rectangles(lg,rg)
        for key in lg.keys()&rg.keys():
            total['distinct_projected_pairs']+=check_rectangles(lg[key],rg[key])
        total['fixtures']+=1
        total['certified_native_fixtures']+=genuine
        total['proper_outputs']+=factor is not None
        total['incidental_splits']+=bool(factor and not genuine)
        total.update(stats)
        if i<5: cases[label]={'genuine':genuine,'factor':factor,'counters':dict(stats)}
    print(json.dumps({'totals':dict(total),'hand_fixtures':cases},sort_keys=True,indent=2))


if __name__=='__main__':run()
