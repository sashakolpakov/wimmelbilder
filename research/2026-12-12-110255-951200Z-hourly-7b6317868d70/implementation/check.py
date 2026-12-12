"""Small exact laws and seeded implementation controls; see protocol.md."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod
import json
import random

import two_tag_sampler as t


def likelihood(x,p):
    return 1 if x==0 else 1+t.fejer.jacobi(x,p)


def coefficient_row(p,u,positive):
    ans=defaultdict(int)
    for a,b in product(range(p),repeat=2):
        s=(u*u+a*u+b)%p
        w=(u**4+a*u*u+b)%p
        y=(1+a+b)%p
        weight=likelihood(s,p)*(likelihood(w,p) if positive else 1)
        ans[(s,y)]+=weight
    return {key:F(value,p*p) for key,value in ans.items() if value}


def local_s(p,positive,coincident):
    if positive and coincident:
        return {s:F(1 if s==0 else 4,2*p-1)
                for s in range(p) if s==0 or t.fejer.jacobi(s,p)==1}
    return {s:F(likelihood(s,p),p) for s in range(p) if likelihood(s,p)}


def tensor(rows):
    ans={():F(1)}
    for row in rows:
        ans={word+(x,):weight*value for word,weight in ans.items()
             for x,value in row.items()}
    return ans


counts=defaultdict(int)
for p in (3,5,7):
    literal={(u,positive):coefficient_row(p,u,positive)
             for u in range(1,p) for positive in (False,True)}
    for (u,positive),joint in literal.items():
        mass=sum(joint.values())
        expected_mass=F(2*p-1,p) if u==1 and positive else F(1)
        assert mass==expected_mass
        direct={key:value/mass for key,value in joint.items()}
        formula=defaultdict(F)
        if u==1:
            formula.update({(s,s):a for s,a in local_s(p,positive,True).items()})
        else:
            ws=local_s(p,False,False) if positive else {w:F(1,p) for w in range(p)}
            for s,a in local_s(p,False,False).items():
                for w,b in ws.items():
                    y=((1-u)*(1-u*u)+((1+u)*s-w)*pow(u,-1,p))%p
                    formula[(s,y)]+=a*b
        assert direct==dict(formula)
        counts['literal_row_laws']+=1
        counts['literal_joint_entries']+=len(direct)
    for length in (1,2,3):
        for signs in product((False,True),repeat=length):
            literal_bank=defaultdict(F)
            for u in range(1,p):
                rows=[]
                for sign in signs:
                    row=defaultdict(F)
                    for (s,y),weight in literal[(u,sign)].items():
                        row[s]+=weight
                    rows.append(row)
                for word,weight in tensor(rows).items():
                    literal_bank[word]+=weight/F(p-1)
            total=sum(literal_bank.values())
            literal_bank={word:weight/total for word,weight in literal_bank.items()}
            formula=defaultdict(F)
            alpha=t._alpha(p,sum(signs))
            for coincident,weight in ((True,alpha),(False,1-alpha)):
                for word,mass in tensor([local_s(p,sign,coincident) for sign in signs]).items():
                    formula[word]+=weight*mass
            assert literal_bank==dict(formula)
            counts['shared_parent_S_banks']+=1
            counts['shared_parent_S_entries']+=len(formula)

for p,q in ((3,5),(5,3),(5,7),(7,5),(7,11)):
    n=p*q
    for m in (1,2,3,512*(2*n-1).bit_length()):
        weights=t._type_weights(p,q,m)
        eta=t._eta(n,m)
        residual=t._residual_weights(p,q,m,eta)
        assert sum(weights)==sum(residual)==1 and min(residual)>=0
        assert tuple(eta*a+(1-eta if j==0 else 0) for j,a in enumerate(residual))==weights
        if m>3:
            assert eta==F(1,n*n)
        counts['exact_residual_mixtures']+=1
    g=next(a for a in range(n) if t.fejer.jacobi(a,n)==-1)
    x=next(a for a in range(n) if t.fejer.jacobi(a,p)==t.fejer.jacobi(a,q)==-1)
    tags=(g,)*3+(g*x%n,)*3
    for typ in product((False,True),repeat=2):
        values,ys=t._known_type_values(p,q,tags,typ,random.Random(100*n+2*typ[0]+typ[1]))
        assert len(values)==len(ys)==6
        for s,y in zip(values,ys):
            assert 0<=s<n and 0<=y<n
            assert all(s%r==0 or t.fejer.jacobi(s,r)==1 for r in (p,q))
            for r,c in zip((p,q),typ):
                assert not c or (s-y)%r==0
        counts['known_type_smoke_banks']+=1

for n,p,q in ((15,3,5),(35,5,7)):
    for g in range(n):
        if t.fejer.jacobi(g,n)!=-1:
            continue
        for x in range(n):
            if t.fejer.jacobi(x,n)!=1:
                continue
            square=t.fejer.jacobi(x,p)==1
            assert square==(t.fejer.jacobi(g,p)==t.fejer.jacobi(g*x,p))
            assert square==(t.fejer.jacobi(g,q)==t.fejer.jacobi(g*x,q))
            counts['tag_relation_cases']+=1

stats={}
for n,p,q in ((15,3,5),(35,5,7),(77,7,11)):
    tags=tuple(a for a in range(n) if t.fejer.jacobi(a,n)==-1)
    for seed in range(12):
        values=t.sample_values(n,tags,rng=random.Random(100*n+seed),stats=stats)
        assert len(values)==len(tags)
        assert all(0<=s<n and all(s%r==0 or t.fejer.jacobi(s,r)==1 for r in (p,q)) for s in values)
        counts['S_only_smoke_banks']+=1
    g=tags[0]
    opposite=next(a for a in range(n) if t.fejer.jacobi(a,p)==t.fejer.jacobi(a,q)==-1)
    for relation,x in (('square',1),('opposite',opposite)):
        for m in (1,2):
            for seed in range(4):
                bank=t.sample_pair(n,g,x,relation,m=m,rng=random.Random(1000*n+100*m+seed),stats=stats)
                assert len(bank.values)==len(bank.reports)==2*m
                assert all(0<=a<n for a in bank.values+bank.reports)
                counts['pair_smoke_banks']+=1

n=15
g=next(a for a in range(n) if t.fejer.jacobi(a,n)==-1)
b=next(a for a in range(n) if t.fejer.jacobi(a,3)==t.fejer.jacobi(a,5)==-1)
for relation,x in (('square',1),('opposite',b)):
    bank=t.sample_pair(n,g,x,relation,rng=random.Random(3901 if relation=='square' else 3902),stats=stats)
    assert len(bank.values)==len(bank.reports)==1024*(2*n-1).bit_length()
    assert all(0<=a<n for a in bank.values+bank.reports)
    counts['canonical_pair_banks']+=1

class RecordingRandom(random.Random):
    pass

for setup in (b,1,None):
    source=t.FreshTags(n,pseudosquare=setup,rng=RecordingRandom(800+(setup or 0)))
    for _ in range(8):
        result=source.draw(g=g,m=1,stats=stats)
        assert t.fejer.jacobi(result.g,n)==-1 and t.fejer.jacobi(result.x,n)==1
        assert len(result.values)==len(result.reports)==2
        assert all(0<=a<n for a in result.values+result.reports)
        counts['fresh_smoke_banks']+=1
    if setup==1:
        assert source._b==1  # Deliberately wrong promise still terminates.

# Exhaust the fresh generator itself: genuine b makes (e,z) map uniformly
# onto the full Jacobi-plus set, and parity e is its actual squareclass.
fresh_counts=defaultdict(int)
for e in (0,1):
    for z in range(n):
        if t.fejer.jacobi(z,n)==0:
            continue
        x=pow(b,e,n)*z*z%n
        assert (t.fejer.jacobi(x,3)==1)==(e==0)
        fresh_counts[x]+=1
assert set(fresh_counts)=={x for x in range(n) if t.fejer.jacobi(x,n)==1}
assert len(set(fresh_counts.values()))==1
counts['exact_fresh_generator_pairs']=sum(fresh_counts.values())
assert t.sample_values(15,(),rng=random.Random(0))==()

print(json.dumps({'scope':'Exact small-field algebra and seeded implementation controls; no distributional claim from smoke draws.',
                  'counts':dict(sorted(counts.items())), 'work_counters':dict(sorted(stats.items()))},indent=2,sort_keys=True))
