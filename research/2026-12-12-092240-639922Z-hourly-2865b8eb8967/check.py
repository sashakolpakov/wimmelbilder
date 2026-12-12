"""Exact finite order sums, with grouped singleton orders."""
from fractions import Fraction as Q
from math import gcd,prod
import json


def phi(d):
    return sum(gcd(i,d)==1 for i in range(1,d+1))


def summaries(p,signs):
    k=len(signs); denom=total_one=mixed=equal=Q(0)
    residual=p-1
    for d in range(1,k+1):
        if (p-1)%d:
            continue
        mult=phi(d)
        residual-=mult
        blocks=[signs[j::d] for j in range(d)]
        full=[all(y==b[0] for y in b) for b in blocks]
        weights=[Q(1+((p-1)*2**(len(b)-1) if good else 0),p)
                 for good,b in zip(full,blocks)]
        numerator=mult*prod(weights)
        denom+=numerator
        if d==1:
            total_one=numerator
        if not all(full):
            mixed+=numerator
        if d==1:
            equal+=numerator
        else:
            a,b=[Q(1,p)/x for x in weights[:2]]
            p_eq=a*b
            if full[0] and full[1] and signs[0]==signs[1]:
                p_eq+=(1-a)*(1-b)*Q(2,p-1)
            equal+=numerator*p_eq
    denom+=residual
    singleton_eq=Q(1,p*p)
    if signs[0]==signs[1]:
        singleton_eq+=Q(2*(p-1),p*p)
    equal+=residual*singleton_eq
    return total_one/denom,mixed/denom,equal/denom


def run():
    D=8; allcounts={}
    for p in (257,1009,12289):
        dev=alternating=Q(0)
        for k in range(2,81):
            pure,_,_=summaries(p,[1]*k)
            estimate=Q(2**(k-1),
                       Q(101*p,100)-1+sum(phi(d)*(2**(k-d)-1)
                                          for d in range(1,min(k,D+1)) if (p-1)%d==0))
            dev=max(dev,abs(estimate-pure))
            _,m,_=summaries(p,[(-1)**i for i in range(k)])
            alternating=max(alternating,m)
        assert dev <= 12*(Q(1,100)+Q(1,p)+Q(D+2,2**D))
        assert alternating<=Q(12,p)
        allcounts[p]={"largest_common_error":float(dev),"largest_alternating_mixed":float(alternating)}
    p,q=1009,1013
    b=next(x for x in range(2,p) if all(pow(x,(r-1)//2,r)==r-1 for r in (p,q)))
    def z(signs):
        return 1-prod(1-summaries(r,signs)[2] for r in (p,q))
    plus=z([1]*10);minus=z([-1]+[1]*9)
    return {"by_prime":allcounts,"paired_fixture":{"p":p,"q":q,"b":b,
            "square_zero_probability":float(plus),"nonsquare_zero_probability":float(minus),
            "square_exact":str(plus),"nonsquare_exact":str(minus)}}

print(json.dumps(run(),indent=2,sort_keys=True))
