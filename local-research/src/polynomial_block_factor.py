#!/usr/bin/env python3
"""Toy baby-step/giant-step factorization with schoolbook polynomial arithmetic.

Uses only monic polynomial reductions over Z/NZ, no division by nonunits.
This is not a fast-multiplication implementation and proves no new complexity.
"""
import argparse
import json
import math
import time


class Ring:
    def __init__(self,n):
        self.n=n
        self.multiplies=0

    def mul(self,a,b):
        out=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                out[i+j]=(out[i+j]+x*y)%self.n
                self.multiplies+=1
        return self.trim(out)

    def rem_monic(self,a,b):
        out=self.trim(a[:])
        if b[-1] != 1:
            raise ValueError('divisor must be monic')
        while len(out)>=len(b):
            c=out[-1]
            offset=len(out)-len(b)
            if c:
                for j,v in enumerate(b[:-1]):
                    out[offset+j]=(out[offset+j]-c*v)%self.n
                    self.multiplies+=1
            out.pop()
        return self.trim(out)

    @staticmethod
    def trim(a):
        while len(a)>1 and a[-1]==0:
            a.pop()
        return a


def make_tree(ring, values):
    if len(values)==1:
        return ([-values[0] % ring.n,1], None, None)
    middle=len(values)//2
    left=make_tree(ring,values[:middle])
    right=make_tree(ring,values[middle:])
    return (ring.mul(left[0],right[0]), left, right)


def evaluate(ring,poly,tree):
    rem=ring.rem_monic(poly,tree[0])
    if tree[1] is None:
        return [rem[0] if rem else 0]
    return evaluate(ring,rem,tree[1])+evaluate(ring,rem,tree[2])


def search(n, baby=None):
    if n < 4:
        raise ValueError('N >= 4 required')
    started=time.perf_counter()
    root=math.isqrt(n)
    count=max(1,root-1)
    size=math.isqrt(count)
    if size*size<count:
        size+=1
    if baby is not None:
        if baby < 1:
            raise ValueError('baby width must be positive')
        size=baby
    if size>10000:
        raise ValueError('toy implementation limits baby width to 10000')
    rows=(count+size-1)//size
    if rows>10000:
        raise ValueError('toy implementation limits row count to 10000')
    ring=Ring(n)
    # Q(X) = product_{i=0}^{size-1} (X+i), formed by root tree.
    baby_tree=make_tree(ring,[-i for i in range(size)])
    points=[2+size*j for j in range(rows)]
    giant_tree=make_tree(ring,points)
    values=evaluate(ring,baby_tree[0],giant_tree)
    gcd_calls=0
    replay_checks=0
    found=None
    for point,value in zip(points,values):
        g=math.gcd(value,n)
        gcd_calls+=1
        if 1<g<n:
            found=g
            break
        if g==n:
            # Recover a proper factor when multiple nonunits collide.
            for x in range(point,point+size):
                replay_checks+=1
                g=math.gcd(x,n)
                gcd_calls+=1
                if 1<g<n:
                    found=g
                    break
            if found is not None:
                break
    return {'N':n,'baby_width':size,'giant_rows':rows,
            'represented_candidates':size*rows,'ring_multiplications':ring.multiplies,
            'gcd_calls':gcd_calls,'replay_checks':replay_checks,
            'factor':found,'verified':found is not None and 1<found<n and n%found==0,
            'seconds':time.perf_counter()-started}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=101*113)
    ap.add_argument('--baby-width',type=int)
    args=ap.parse_args()
    try:
        print(json.dumps(search(args.n,args.baby_width),indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__ == '__main__':
    main()
