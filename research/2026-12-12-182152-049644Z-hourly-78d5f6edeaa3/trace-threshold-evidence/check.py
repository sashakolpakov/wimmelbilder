from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
import json
from flint import fmpz
from pooled import threshold,chi


def primes(start,k,n):
    arms=[]
    z=start+(3-start)%4
    while len(arms)<k:
        if fmpz(z).is_prime() and n%z: arms.append(z)
        z+=4
    return arms


def random_c(n,ell,rng):
    a=rng.randrange(1,ell)
    return (a-chi(n,ell)*n*pow(a,-1,ell))%ell


def panel(n,arms,p,number,rng,reverse=False):
    q=n//p; row=[]
    for i,ell in enumerate(arms):
        cstar=(-p+chi(n,ell)*q)%ell
        if reverse:
            row.append(-cstar%ell)
        elif i<number:
            row.append(cstar)
        else:
            c=random_c(n,ell,rng)
            while c==cstar: c=random_c(n,ell,rng)
            row.append(c)
    return row


def grade(n,arms,row,cands,threshold_hits):
    return sorted((p,h) for p in cands if p<=n//p
                  for h in [sum((c+p-chi(n,ell)*(n//p))%ell==0 for ell,c in zip(arms,row,strict=True))]
                  if h>=threshold_hits)


def run():
    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    rg=Random(12121808)
    arms=primes(16384,96,n); r=82
    cases=[("public_unconditioned",[random_c(n,ell,rg) for ell in arms]),
           ("planted_threshold",panel(n,arms,p,82,rg)),("planted_short",panel(n,arms,p,81,rg)),
           ("reflected",panel(n,arms,p,0,rg,True))]
    output={}
    for case,row in cases:
        got=threshold(n,arms,row,r,semiprime=True)
        assert got['prime_hits']==grade(n,arms,row,[p,q],r)
        assert got['canonical']==(case=="planted_threshold")
        output[case]=got
    for label,n,cands,planted in (("other_prime",385,[5,7,11],7),("square",121,[11],11)):
        arms=primes(16384,96,n)
        row=panel(n,arms,planted,82,rg)
        got=threshold(n,arms,row,r)
        assert got['prime_hits']==grade(n,arms,row,cands,r)
        assert got['existential'] and got['canonical']==(label=="square")
        assert got['canonical_trial']==min(cands)-1
        output[label]=got
    return output


def poisson(prob):
    masses=[F(1)]
    for pi in prob:
        row=[F(0)]*(len(masses)+1)
        for j,m in enumerate(masses):
            row[j]+=m*(1-pi); row[j+1]+=m*pi
        masses=row
    return masses


def pivotal():
    arms=primes(19,8,385); ps=[F(2,ell-1) for ell in arms]
    exact=poisson(ps)
    full=[F(0)]*9
    index=0
    for bits in product((0,1),repeat=8):
        full[sum(bits)]+=prod(u if b else 1-u for u,b in zip(ps,bits,strict=True))
    assert full==exact
    for i in range(8):
        leave=poisson(ps[:i]+ps[i+1:])
        for r in range(1,9):
            pass0=pass1=F(0)
            for b in product((0,1),repeat=7):
                w=prod(u if bit else 1-u for u,bit in zip(ps[:i]+ps[i+1:],b,strict=True))
                k=sum(b)
                if k>=r: pass0+=w
                if k+1>=r: pass1+=w
            assert pass1-pass0==leave[r-1]
            index+=1
    return dict(arms=arms,arm_pivots=index,atom_patterns=256,
                or_probability=str(1-full[0]),all_probability=str(full[8]))


if __name__=="__main__":
    print(json.dumps(dict(cases=run(),pivotal=pivotal()),indent=2))
