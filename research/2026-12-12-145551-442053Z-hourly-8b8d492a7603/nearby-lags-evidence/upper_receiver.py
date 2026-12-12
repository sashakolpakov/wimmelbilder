from bisect import bisect_right
from fractions import Fraction
from math import isqrt,prod
import json

def absolute_prefix(n,k):
    lo=min(k,(n+1)//2)
    count=k-lo
    return (lo*(lo-1)+count*(2*n-lo-k+1))//2

def lower_bound(n,read):
    left=isqrt(n)
    if left*left<n:
        left+=1
    right=n-1
    count=0
    while left<right:
        mid=(left+right)//2
        if read(mid,count)>Fraction(1,4):
            right=mid
        else:
            left=mid+1
        count+=1
    assert 1<left<n and n%left==0
    return left,count

def run():
    cases=[]
    for factors in [[(19,2)],[(19,5)],[(19,1),(23,1),(29,1)],[(19,2),(23,3)],
                    [(p,1) for p in (23,29,31,37)],[(1009,1),(1013,1)],[(1009,2),(1013,1)]]:
        n=prod(p**e for p,e in factors)
        ds=[1]
        for p,e in factors:
            ds=[a*p**i for a in ds for i in range(e+1)]
        ds.sort()
        def read(t,mode,iteration):
            i=bisect_right(ds,t)
            d,e=ds[i-1:i+1]
            literal=Fraction(2*(absolute_prefix(n,e)-absolute_prefix(n,d)),n*(e-d))
            bias=(mode if mode!=0 else (-1)**iteration)
            return literal+Fraction(bias,16)
        runs=[lower_bound(n,lambda t,i:read(t,mode,i)) for mode in (-1,0,1)]
        assert all(f==n//min(p for p,e in factors) for f,k in runs)
        cases.append(dict(n=n,verified_factor=runs[0][0],calls=[k for _,k in runs]))
    return cases
if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
