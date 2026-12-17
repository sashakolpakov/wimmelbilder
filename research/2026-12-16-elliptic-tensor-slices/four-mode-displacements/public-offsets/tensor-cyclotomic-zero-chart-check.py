"""Enumerate small balanced semiprimes and test the unshifted odd-degree criteria directly."""
from collections import Counter
from math import comb, gcd, isqrt
from pathlib import Path
import json


def primes(top):
    return [r for r in range(2,top+1) if all(r%t for t in range(2,isqrt(r)+1))]


def evaluate(d,p,q):
    g=(d-1)//2
    n=p*q
    def coefficient(k):
        if k%d:
            return 0
        h=k//d
        return comb(2*h,h)*pow(pow(4,-1,n),h,n)%n
    rows=[[coefficient(i*n-j) for j in range(1,g+1)] for i in range(1,g+1)]
    row_grade=gcd(n,*rows[0])
    # Every row and column has at most one potentially nonzero entry.
    det=1
    for row in rows:
        nonzero=[v for v in row if v]
        assert len(nonzero)<=1
        det=det*sum(nonzero)%n
    actual=gcd(n,det)
    desired=p if p%d==q%d==1 and (d-1)*(q-1)>=d*p else None
    assert (actual if 1<actual<n else None)==desired
    wanted=None
    if n%d<=g and (p%d<=g)!=(q%d<=g):
        # A carry comes from the OTHER prime's high residue.
        wanted=p if q%d>g else q
    assert (row_grade if 1<row_grade<n else None)==wanted
    return desired is not None,wanted is not None


if __name__=='__main__':
    out={}
    for d in range(5,24,2):
        rr=[r for r in primes(101) if r>d]
        count=Counter()
        for p in rr:
            for q in rr:
                if p<q<=2*p:
                    det,row=evaluate(d,p,q)
                    count['pairs']+=1
                    count['det_splits']+=det
                    count['row_splits']+=row
        out[str(d)]=count
    print(json.dumps(out,indent=1))
