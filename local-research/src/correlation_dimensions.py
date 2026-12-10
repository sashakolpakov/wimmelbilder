#!/usr/bin/env python3
"""Finite-dimensional correlation identities, with factor-oracle comparison."""
import argparse
import itertools
import json
import math
from correlation_blocks import direct_block, oracle_block_inclusion
from distributed_gcd_sampling import prime


def shifted(n, dimension):
    if n < 2 or dimension < 1:
        raise ValueError('N >= 2 and dimension >= 1 required')
    return direct_block(n, 0, n, tuple(range(dimension)))


def independent_direct(n, dimension, max_points=1000000):
    if n < 2 or dimension < 1 or n**dimension > max_points:
        raise ValueError('invalid dimensions or grid exceeds bound')
    count=0
    gcds=0
    for vector in itertools.product(range(n), repeat=dimension):
        good=True
        for x in vector:
            gcds += 1
            if math.gcd(x,n) != 1:
                good=False
                break
            gcds += 1
            if math.gcd(x+1,n) != 1:
                good=False
                break
        count += good
    return {'count':count,'grid_points':n**dimension,'gcd_calls':gcds}


def oracle_shifted(p,q,dimension):
    if not prime(p) or not prime(q) or p==q or dimension < 1:
        raise ValueError('distinct prime factors and positive dimension required')
    # Number of excluded classes is min(dimension, r) for consecutive offsets.
    return max(0,p-dimension)*max(0,q-dimension)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--p', type=int, default=101)
    ap.add_argument('--q', type=int, default=113)
    ap.add_argument('--dimensions', nargs='+', type=int, default=[1,2,3,4])
    args=ap.parse_args()
    try:
        n=args.p*args.q
        if n>1000000:
            raise ValueError('N exceeds direct demonstration limit')
        data=[]
        for d in args.dimensions:
            public=shifted(n,d)
            oracle=oracle_shifted(args.p,args.q,d)
            block=oracle_block_inclusion(args.p,args.q,0,n,tuple(range(d)))
            data.append({'dimension':d,'public':public,'oracle_count':oracle,
                         'oracle_intersection_terms':block['intersection_terms'],
                         'factor_oracle':True})
        print(json.dumps({'N':n,'results':data},indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__ == '__main__':
    main()
