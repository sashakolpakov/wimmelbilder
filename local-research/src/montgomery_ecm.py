#!/usr/bin/env python3
"""Toy x-only Montgomery-curve ECM with full bounded curve costs."""
import argparse
import json
import math
import random
import time
from period_lcm_factor import prime_powers


class Arithmetic:
    def __init__(self,n,a24):
        self.n=n; self.a24=a24; self.multiplies=0; self.doubles=0; self.adds=0
    def mul(self,a,b):
        self.multiplies+=1
        return a*b%self.n
    def dbl(self,P):
        self.doubles+=1
        n=self.n; x,z=P
        aa=self.mul((x+z)%n,(x+z)%n)
        bb=self.mul((x-z)%n,(x-z)%n)
        e=(aa-bb)%n
        return self.mul(aa,bb),self.mul(e,(bb+self.mul(self.a24,e))%n)
    def add(self,P,Q,D):
        self.adds+=1
        n=self.n; x,z=P; y,w=Q; xd,zd=D
        da=self.mul((y-w)%n,(x+z)%n)
        cb=self.mul((y+w)%n,(x-z)%n)
        plus=(da+cb)%n; minus=(da-cb)%n
        return self.mul(zd,self.mul(plus,plus)),self.mul(xd,self.mul(minus,minus))
    def ladder(self,k,P):
        if k<0: raise ValueError('scalar must be nonnegative')
        left=(1,0); right=P
        for bit in bin(k)[2:]:
            add=self.add(left,right,P)
            if bit=='0': left,right=self.dbl(left),add
            else: left,right=add,self.dbl(right)
        return left


def search(n,bound=100,max_curves=10,seed=42):
    if n<5 or n%2==0 or bound<2 or bound>100000 or max_curves<1:
        raise ValueError('odd N >= 5, bound 2..100000 and positive curve cap required')
    started=time.perf_counter(); rng=random.Random(seed)
    powers=prime_powers(bound)
    inv4=pow(4,-1,n)
    stats={'N':n,'bound':bound,'max_curves':max_curves,'seed':seed,
           'curves_attempted':0,'singular_curves':0,'collisions':0,'gcd_calls':0,
           'ladder_modular_multiplications':0,'doublings':0,'differential_additions':0,
           'prime_powers_processed':0,'factor':None,'exit':None}
    for _ in range(max_curves):
        stats['curves_attempted']+=1
        A=rng.randrange(n); x=rng.randrange(n)
        g=math.gcd((A*A-4)%n,n); stats['gcd_calls']+=1
        if 1<g<n:
            stats.update(factor=g,exit='discriminant_factor',seconds=time.perf_counter()-started)
            return stats
        if g==n:
            stats['singular_curves']+=1
            continue
        ring=Arithmetic(n,((A+2)*inv4)%n)
        P=(x,1)
        for _,power in powers:
            stats['prime_powers_processed']+=1
            P=ring.ladder(power,P)
            g=math.gcd(P[1],n); stats['gcd_calls']+=1
            if g!=1: break
        stats['ladder_modular_multiplications']+=ring.multiplies
        stats['doublings']+=ring.doubles
        stats['differential_additions']+=ring.adds
        if 1<g<n:
            stats.update(factor=g,exit='projective_z_factor',seconds=time.perf_counter()-started)
            return stats
        if g==n: stats['collisions']+=1
    stats.update(exit='curve_cap',seconds=time.perf_counter()-started)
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
