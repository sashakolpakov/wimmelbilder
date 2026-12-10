#!/usr/bin/env python3
"""Bounded toy affine elliptic-curve factor search; no production guarantees."""
import argparse
import json
import math
import random
import time
from period_lcm_factor import prime_powers


class FoundFactor(Exception):
    def __init__(self,factor): self.factor=factor


class DegenerateCurve(Exception):
    pass


class Curve:
    def __init__(self,n,a,stats):
        self.n=n
        self.a=a%n
        self.stats=stats

    def gcd_or_factor(self,v):
        self.stats['gcd_calls']+=1
        g=math.gcd(v,self.n)
        if 1<g<self.n: raise FoundFactor(g)
        return g

    def add(self,P,Q):
        self.stats['point_additions']+=1
        if P is None: return Q
        if Q is None: return P
        n=self.n
        x1,y1=P; x2,y2=Q
        if x1==x2:
            if (y1+y2)%n==0: return None
            if y1!=y2:
                # Same x but distinct non-opposite y is a ring degeneration.
                for v in (y1-y2,y1+y2): self.gcd_or_factor(v)
                raise DegenerateCurve()
            num=(3*x1*x1+self.a)%n
            den=(2*y1)%n
        else:
            num=(y2-y1)%n
            den=(x2-x1)%n
        g=self.gcd_or_factor(den)
        if g==n: raise DegenerateCurve()
        self.stats['inversions']+=1
        slope=num*pow(den,-1,n)%n
        x3=(slope*slope-x1-x2)%n
        y3=(slope*(x1-x3)-y1)%n
        return (x3,y3)

    def mul(self,k,P):
        Q=None
        while k:
            if k&1: Q=self.add(Q,P)
            k//=2
            if k: P=self.add(P,P)
        return Q


def search(n,bound=100,max_curves=10,seed=42):
    if n<5 or n%2==0 or bound<2 or bound>100000 or max_curves<1:
        raise ValueError('odd N >= 5, bound 2..100000 and positive curve cap required')
    start=time.perf_counter()
    powers=prime_powers(bound)
    rng=random.Random(seed)
    stats={'N':n,'bound':bound,'max_curves':max_curves,'seed':seed,
           'curves_attempted':0,'singular_curves':0,'degenerate_curves':0,
           'point_additions':0,'inversions':0,'gcd_calls':0,'prime_powers_processed':0,
           'factor':None,'exit':None}
    for _ in range(max_curves):
        stats['curves_attempted']+=1
        x=rng.randrange(n); y=rng.randrange(n); a=rng.randrange(n)
        b=(y*y-x*x*x-a*x)%n
        disc=(4*a*a*a+27*b*b)%n
        stats['gcd_calls']+=1
        g=math.gcd(disc,n)
        if 1<g<n:
            stats.update(factor=g,exit='discriminant_factor',seconds=time.perf_counter()-start)
            return stats
        if g==n:
            stats['singular_curves']+=1
            continue
        curve=Curve(n,a,stats)
        point=(x,y)
        try:
            for _,power in powers:
                stats['prime_powers_processed']+=1
                point=curve.mul(power,point)
                if point is None:
                    stats['degenerate_curves']+=1
                    break
        except FoundFactor as exc:
            stats.update(factor=exc.factor,exit='point_operation_factor',seconds=time.perf_counter()-start)
            return stats
        except DegenerateCurve:
            stats['degenerate_curves']+=1
    stats.update(exit='curve_cap',seconds=time.perf_counter()-start)
    return stats


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=101*113)
    ap.add_argument('--bound',type=int,default=20)
    ap.add_argument('--curves',type=int,default=10)
    ap.add_argument('--seed',type=int,default=42)
    args=ap.parse_args()
    try:
        print(json.dumps(search(args.n,args.bound,args.curves,args.seed),indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__':main()
