"""Predeclared exhaustive posterior identities; no Monte Carlo."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod
import json
from posterior import LocalPosterior, block_weight, interpolate

def chi(x,p):
    return 0 if x%p==0 else (1 if pow(x,(p-1)//2,p)==1 else -1)

def evaluate(c,x,n):
    z=1
    for a in reversed(c): z=(z*x+a)%n
    return z

def field_case(p,k):
    tables=[tuple(evaluate(c,x,p) for x in range(p)) for c in product(range(p),repeat=k)]
    signs=list(product((-1,1),repeat=k)); totals=Counter(); collisions=Counter()
    for addresses in product(range(p),repeat=k):
        sites=list(dict.fromkeys(addresses)); blocks=[[i for i,x in enumerate(addresses) if x==s] for s in sites]
        m=len(sites)
        actual=Counter(tuple(table[x] for x in addresses) for table in tables)
        expected={}
        for values in product(range(p),repeat=m):
            at=dict(zip(sites,values)); expected[tuple(at[x] for x in addresses)]=p**(k-m)
            cc=interpolate(sites,values,p)
            assert all(sum(c*pow(x,j,p) for j,c in enumerate(cc))%p==y for x,y in zip(sites,values))
        assert actual==expected
        sc=Counter()
        for values,count in actual.items(): sc[tuple(chi(z,p) for z in values)]+=count
        for eps in signs:
            literal=sum(count*prod(1+e*z for e,z in zip(eps,word)) for word,count in sc.items())
            numerator=1
            for block in blocks:
                a=sum(eps[i]==1 for i in block)
                numerator*=int(p*block_weight(p,a,len(block)-a))
            assert literal==p**(k-m)*numerator
            totals[eps]+=literal
            if m<k: collisions[eps]+=literal
    rows=[]
    for eps in signs:
        model=LocalPosterior(p,eps); z=F(totals[eps],p**(2*k)); theta=F(collisions[eps],totals[eps])
        assert model.normalizer()==z and model.collision_probability()==theta
        rows.append({'signs':eps,'normalizer':str(z),'collision':str(theta)})
    return {'p':p,'k':k,'coefficient_address_pairs':p**(2*k),'address_sign_checks':p**k*2**k,'posteriors':rows}

def prime_bases(n):
    return [p for p in range(3,n+1,2) if n%p==0 and all(p%d for d in range(2,isqrt(p)+1))]

def singleton_case(n):
    ps=prime_bases(n); us=[r for r in range(n) if gcd(r,n)==1]
    for r in us:
        counts=Counter()
        for w in range(n):
            g=gcd(pow(w,n.bit_length(),n),n); h=n//g; z0=r*w*w%h
            z=z0 if g==1 else z0+h*((w-z0)*pow(h,-1,g)%g)
            counts[z]+=1
        assert all(counts[z]==prod(1+chi(r,p)*chi(z,p) for p in ps) for z in range(n))
    return {'n':n,'unit_targets':len(us),'raw_draws':n*len(us)}

def lifted_case(addresses):
    n,p,k=9,3,3; eps=tuple(chi(r,p) for r in (1,2,1)); lifts=defaultdict(set); counts=Counter()
    for c in product(range(n),repeat=k):
        vals=tuple(evaluate(c,x,n)%p for x in addresses)
        lifts[tuple(a%p for a in c)].add(prod(1+e*chi(v,p) for e,v in zip(eps,vals)))
        counts[vals]+=1
    assert all(len(s)==1 for s in lifts.values())
    residues=tuple(x%p for x in addresses); sites=list(dict.fromkeys(residues)); expected={}
    for vals in product(range(p),repeat=len(sites)):
        at=dict(zip(sites,vals)); expected[tuple(at[x] for x in residues)]=n**k//p**len(sites)
    assert counts==expected
    return {'n':n,'k':k,'addresses':addresses,'coefficient_words':n**k}

def main():
    out={'field_cases':[field_case(p,k) for p,k in ((3,3),(5,3),(7,3),(3,4),(5,4))],
         'ticket_domination':[],'singleton_reverse':[singleton_case(n) for n in (9,25,15,45)],
         'higher_digits':[lifted_case(t) for t in ((0,1,2),(0,3,6),(0,1,4))]}
    for k in (3,4):
        for p in (101,257,1009):
            if p<8*k*k: continue
            ticket=1-F(p-1,p)**(4*k*k)
            for plus in range(k+1):
                theta=LocalPosterior(p,(1,)*plus+(-1,)*(k-plus)).collision_probability()
                assert theta<=F(2*k*k,p) and theta<=ticket
            out['ticket_domination'].append({'p':p,'k':k,'sign_counts':k+1,'tickets':4*k*k})
    out['coefficient_address_pairs']=sum(r['coefficient_address_pairs'] for r in out['field_cases'])
    out['address_sign_checks']=sum(r['address_sign_checks'] for r in out['field_cases'])
    print(json.dumps(out,sort_keys=True,indent=2))

if __name__=='__main__': main()
