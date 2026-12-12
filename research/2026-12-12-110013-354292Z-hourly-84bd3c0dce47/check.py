"""Direct finite conditional and posterior calculations over odd rings."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd, prod
import json

def primes(n):
    return [p for p in range(2,n+1) if n%p==0 and all(p%k for k in range(2,int(p**0.5)+1))]

def divide(a,b):
    r=a[:]
    d=[0]*max(0,len(a)-len(b)+1)
    while len(r)>=len(b):
        i=len(r)-len(b)
        d[i]=r[-1]
        for j,t in enumerate(b): r[i+j]-=d[i]*t
        r.pop()
    return d,r

@cache
def cyclo(n):
    a=[-1]+[0]*(n-1)+[1]
    for k in range(1,n):
        if n%k==0:
            a,r=divide(a,cyclo(k)); assert not any(r)
    return a

def test(n):
    ps=primes(n); units=[i for i in range(n) if gcd(i,n)==1]
    phi=len(units)
    squares={p:Counter(x*x%p for x in range(p)) for p in ps}
    def weight(x): return prod(squares[p][x%p] for p in ps)
    second={}
    for w in range(n):
        weights=[prod(1 if w%p==0 else squares[p][t*pow(w,-1,p)%p] for p in ps) for t in units]
        assert sum(weights)==phi
        second[w]=sum(weights)//phi
    cond={}
    cells=0
    for u in units:
        d=gcd(u-1,n)
        counts=Counter()
        for a,b in product(range(n),repeat=2):
            s=(u*u+a*u+b)%n; w=(u**4+a*u*u+b)%n; delta=(s-1-a-b)%n
            counts[s,delta]+=weight(s)*second[w]
        total=sum(counts.values()); assert total==n*n
        marginal=[sum(counts[x,z] for x in range(n)) for z in range(n)]
        for x,z in product(range(n),repeat=2):
            assert counts[x,z]==weight(x)*d*int(z%d==0)
            cells+=1
        # Literal complex coefficient can be certified over the cyclotomic quotient.
        vec=marginal[:]
        vec[0]-=total*int(u==1)
        assert not any(divide(vec,cyclo(n))[1])
        cond[u]=int(u==1)
    profiles=[[F(0),F(1,2),F(1)],[F(-1),F(1,3),F(1,2)]]
    profile_checks=0
    for profile in profiles:
        w=prod(1+t/2 for t in profile)
        weights={u:prod(1+t*cond[u]/2 for t in profile) for u in units}
        mu=sum(weights.values())/phi
        assert mu==1+(w-1)/phi
        ambient=sum((w if k==1 else F(1)) for k in range(n))
        acc=sum(weights.values())/ambient
        assert acc==(phi-1+w)/(n-1+w)
        for u in units:
            assert weights[u]/(phi*mu)==(w if u==1 else 1)/(ambient*acc)
            profile_checks+=1
    return dict(n=n,parents=phi,coefficient_states=phi*n*n,compared_cells=cells,
                second_target_averages=n,native_posterior_comparisons=profile_checks)

def ladder(n):
    factors=primes(n); phi=sum(gcd(a,n)==1 for a in range(n))
    l=(2*n-1).bit_length(); A=F(3,2)**(5*l)-1; mu=1+A/phi
    for eps in (F(-1,4),F(1,4)):
        assert min(range(1,n+1),key=lambda c:abs(1+A/c-mu-eps))==phi
    odd=phi
    while odd%2==0:odd//=2
    hits=0; tested=0
    for a in range(1,n):
        if gcd(a,n)>1:continue
        tested+=1; x=pow(a,odd,n)
        while x!=1:
            if 1<gcd(x-1,n)<n:
                hits+=1;break
            x=x*x%n
    if len(factors)>=2:assert 2*hits>=tested
    return dict(n=n,phi=phi,unit_bases=tested,proper_gcd_bases=hits)
if __name__=='__main__':
    print(json.dumps(dict(laws=[test(n) for n in (9,15,21,25,27,45)],
                          decodes=[ladder(n) for n in (9,15,21,25,27,45,175)]),indent=2))
