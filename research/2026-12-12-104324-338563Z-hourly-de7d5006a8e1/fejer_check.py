"""Certify the small Fourier identities in the integral cyclotomic quotient."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json


def divide(a,b):
    r=list(a)
    q=[0]*max(1,len(a)-len(b)+1)
    while len(r)>=len(b):
        i=len(r)-len(b)
        q[i]=r[-1]
        for j,c in enumerate(b):
            r[i+j]-=q[i]*c
        r.pop()
    return q,r


@lru_cache(None)
def cyclo(n):
    poly=[-1]+[0]*(n-1)+[1]
    for d in range(1,n):
        if n%d==0:
            poly,rem=divide(poly,cyclo(d))
            assert not any(rem)
    return poly


def run(p,q):
    n=p*q
    phi=cyclo(n)
    fourier=hard=0
    for d in (1,q-1,q,q+1,2*q-1):
        for s in range(p):
            for z in range(n):
                counts=[0]*n
                for f in range(s,n,p):
                    # D*n times noise pmf has exponential coefficients D-|k|.
                    for k in range(1-d,d):
                        counts[k*(z-f)%n]+=d-abs(k)
                counts[0]-=q*d
                if d>q:
                    for sign in (-1,1):
                        counts[(sign*q*(z-s))%n]-=q*(d-q)
                assert not any(divide(counts,phi)[1])
                fourier+=1
    tickets=sum(int(a%q==0 or b%q==0) for a,b in product(range(n),repeat=2))
    assert F(tickets,n*n)*F(q*q,(2*q-1)*(q-1))==F(1,q-1)
    for J in (2,3,5):
        delta=min(F(1),F(2*p*J,n))
        for s in range(p):
            mass=[]
            common=[]
            residual=[]
            for j in range(J):
                lo,hi=j*n//J,(j+1)*n//J
                r=F(hi-lo,n)
                val=F(sum(y%p==s for y in range(lo,hi)),q)
                mass.append(val)
                common.append((1-delta)*r)
                residual.append((val-(1-delta)*r)/delta)
                assert 0<=residual[-1] and (delta==1 or residual[-1]<=2*r)
            assert sum(residual)==1
            for j,k in product(range(J),repeat=2):
                assert (common[j]+delta*residual[j])*(common[k]+delta*residual[k])==mass[j]*mass[k]
                hard+=1
    return {'p':p,'q':q,'cyclotomic_comparisons':fourier,'two_ticket_pairs':n*n,
            'hard_gate_products':hard}


print(json.dumps([run(*x) for x in ((5,7),(7,5),(5,11))],indent=2,sort_keys=True))
