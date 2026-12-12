"""Independent large-multiplicity and short-window checks with Decimal."""
import json
import math
from decimal import Decimal, getcontext
from functools import cache

getcontext().prec = 85
F = Decimal


@cache
def parameters(x):
    return (F(2)-1/F(x)).ln(), F(x).ln(), F(x-2).ln()


def centre(x,t):
    ulog,xlog,base = parameters(x)
    return (t*xlog+base)/ulog


def logistic(x):
    if abs(x)>210:
        return F(int(x>0))
    return 1/(1+(-x).exp())


def local(p,h,t):
    ulog,xlog,base=parameters(p)
    delta=F(2*p-1)/(p*p)
    alpha=(logistic((h+t)*ulog-base)+logistic(h*ulog-t*xlog-base))/2
    return delta+(1-delta)*alpha


def mass(pp,h,t):
    return math.prod(local(p,h,t) for p in pp)


def list_window(n,t,lo,hi):
    # Monotone binary inversion using only the modulus and the supplied bounds.
    def lower(level):
        left,right=12,n+1
        while right-left>1:
            mid=(left+right)//2
            if centre(mid,t)<level:
                left=mid
            else:
                right=mid
        return right
    lo_x,hi_x=lower(lo),min(n,lower(hi))
    found=[x for x in range(lo_x,hi_x+1) if n%x==0]
    return found, max(0,hi_x-lo_x+1)


def prime(x):
    return x>1 and all(x%d for d in range(2,math.isqrt(x)+1))


def run(pp,ee,t):
    n=math.prod(p**e for p,e in zip(pp,ee))
    L=(2*n-1).bit_length()
    K=10*(t+1)*(L+1)
    low,high=0,K
    comparisons=0
    while high-low>1:
        mid=(low+high)//2
        comparisons+=1
        if mass(pp,mid,t)<F("0.76"):
            low=mid
        else:
            high=mid
    found,count=list_window(n,t,low-8*F(20*L).ln()-2,high+12)
    assert max(pp) in found
    centers=[int(centre(p,t)) for p in pp]
    checks=0
    error=F(0)
    b=30
    g=8*(b+F(20*L).ln()+4)
    at=[]
    for s in (1,9):
        for h in [1,K]+centers:
            ds,_=list_window(n,t,h-g-2,h+s+g+2)
            listed=[p for p in ds if prime(p)]
            estimated=math.prod((local(p,h,t)/local(p,h+s,t) for p in listed),start=F(1))
            exact=mass(pp,h,t)/mass(pp,h+s,t)
            error=max(error,abs(estimated/exact-1))
            assert abs(estimated/exact-1)<F(2)**-b
            checks+=1
            if s==1 and h==centers[-1]:
                at.append(float(estimated))
    return dict(n=n,t=t,low=low,max_prime=max(pp),comparisons=comparisons,
                window_site_count=count,primes_in_winning_window=[x for x in found if prime(x)],
                ratio_checks=checks,max_relative_error=str(error),adjacent_at_last_centre=at[0])


if __name__=="__main__":
    fixtures=(((1009,1013),(1,1)),((17,31,53),(2,1,1)),((13,65537,1000003),(1,1,1)))
    print(json.dumps([run(pp,ee,t) for pp,ee in fixtures for t in (2**12,2**64)],
                     indent=2))
