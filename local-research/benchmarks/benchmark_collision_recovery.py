#!/usr/bin/env python3
"""Exhaustive small-N unit-base audit of merged-period collision splitting."""
import collections
import json
import math
from period_lcm_factor import prime_powers
from period_collision_recovery import search


def main():
    report=[]
    for p,q,bound in ((11,13,13),(101,113,25),(101,113,10)):
        n=p*q
        exponent=math.prod(x for _,x in prime_powers(bound))
        lam=math.lcm(p-1,q-1)  # factor oracle used only to label this finite test.
        exits=collections.Counter()
        for base in range(1,n):
            if math.gcd(base,n)!=1:
                continue
            # search accepts bases >=2; base 1 is known to collide without splitting.
            if base==1:
                exits['collision_without_split']+=1
                continue
            r=search(n,bound,base)
            if r['factor'] is not None:
                assert 1<r['factor']<n and n%r['factor']==0
            exits[r['exit']]+=1
        report.append({'N':n,'bound':bound,'lambda_divides_M_oracle':exponent%lam==0,
                       'units':(p-1)*(q-1),'exits':dict(exits)})
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
