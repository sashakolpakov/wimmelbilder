"""Enumerate the whole public two-row menu using no factor labels."""
from itertools import combinations
from math import gcd
import json
from check import X, find_with_public_blocks


def run(n):
    menu = [(j,s) for j in (-1,0,1) for s in range(-8,9)
            if s and n+s>=2 and gcd(n,n+s)==1]
    pairs = calls = 0
    for x,y in combinations(menu,2):
        if x[0]==y[0] or gcd(n+x[1],n+y[1])!=1:
            continue
        pairs+=1
        rows = [(n+s, X**2+j*X+1) for j,s in (x,y)]
        factors,count=find_with_public_blocks(n,rows)
        calls+=count
        if factors:
            assert all(1<p<n and n%p==0 for p in factors)
            return dict(n=n,menu_rows=len(menu),pairs_tried=pairs,block_calls=calls,
                        first_returned_row_pair=[x,y],verified_factors=factors)
    return dict(n=n,menu_rows=len(menu),pairs_tried=pairs,block_calls=calls,verified_factors=[])


if __name__=="__main__":
    print(json.dumps(run(3713),sort_keys=True,indent=2))
