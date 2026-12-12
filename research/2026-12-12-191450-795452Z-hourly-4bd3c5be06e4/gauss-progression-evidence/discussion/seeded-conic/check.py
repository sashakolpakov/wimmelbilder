"""Exact discussion-only controls; native factors occur only in the grader."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd,isqrt,prod
import json

CATEGORIES=list(product((-1,1),repeat=2))


def chi(a,p):
    a%=p
    return 0 if a==0 else (1 if pow(a,(p-1)//2,p)==1 else -1)


def unit(n,x):return gcd(x,n)==1


def conic(n,x0,u,v):
    """Public-ring arithmetic only. No factor or sign argument."""
    assert unit(n,x0*(x0+1)) and gcd(gcd(u,v),n)==1
    D=((x0+1)*u*u-x0*v*v)%n
    if not unit(n,D):return None,'denominator'
    t=2*(x0*v-(x0+1)*u)*pow(D,-1,n)%n
    y=(1+v*t)%n;z=(1+u*t)%n
    if not unit(n,y*z):return None,'coordinate'
    return (x0*y*y%n,y,z),'accepted'


def local_category(p,x):return chi(x,p),chi(x+1,p)


def reference_categories(p):
    cnt=Counter(local_category(p,x) for x in range(p) if x*(x+1)%p)
    eps=chi(-1,p)
    for i,j in CATEGORIES:
        numerator=p-2-i*eps-j-i*j
        assert numerator%4==0 and cnt[i,j]==numerator//4
        assert F(cnt[i,j],p-2)>=F(1,6)
    assert sum(cnt.values())==p-2
    return {c:F(cnt[c],p-2) for c in CATEGORIES},cnt


def normalize(u,v,p):
    u%=p;v%=p
    assert u or v
    return (1,v*pow(u,-1,p)%p) if u else (0,1)


def projective(n,p,q):
    representatives={};counts=Counter()
    for u in range(n):
        for v in range(n):
            if gcd(gcd(u,v),n)!=1:continue
            key=normalize(u,v,p),normalize(u,v,q)
            counts[key]+=1;representatives.setdefault(key,(u,v))
    assert len(counts)==(p+1)*(q+1)
    assert set(counts.values())=={(p-1)*(q-1)}
    mixed=[key for key in counts if (key[0][0]==0)!=(key[1][0]==0)]
    assert len(mixed)==p+q
    return representatives,dict(primitive_pairs=sum(counts.values()),
        projective_directions=len(counts),representatives_per_direction=(p-1)*(q-1),
        mixed_infinity_directions=len(mixed))


def conic_census(n,p,q):
    pp,cp=reference_categories(p);qq,cq=reference_categories(q)
    good=prod(pp.values())**4*prod(qq.values())**4
    assert good>=F(1,36**16)
    reps,projective_report=projective(n,p,q)
    sites=[x for x in range(n) if unit(n,x*(x+1))]
    grouped=defaultdict(set)
    for x in sites:grouped[local_category(p,x)+local_category(q,x)].add(x)
    assert len(grouped)==16 and len(sites)==(p-2)*(q-2)
    outcomes=Counter();total_lifts=mixed_accepted=tangents=0;min_accept=F(1)
    exemplar_laws={}
    for x0 in sites:
        pattern=local_category(p,x0)+local_category(q,x0)
        histogram=Counter();accepted=0
        for key,(u,v) in reps.items():
            point,status=conic(n,x0,u,v);outcomes[status]+=1
            if point is None:continue
            X,y,z=point;accepted+=1;histogram[X]+=1
            assert ((x0+1)*z*z-x0*y*y-1)%n==0
            assert (X+1-(x0+1)*z*z)%n==0
            assert local_category(p,X)+local_category(q,X)==pattern
            mixed_accepted+=int((key[0][0]==0)!=(key[1][0]==0))
            tangents+=int(y==1 and z==1)
        assert set(histogram)==grouped[pattern] and set(histogram.values())=={16}
        assert accepted==16*len(grouped[pattern])
        assert accepted>=len(reps)/4
        min_accept=min(min_accept,F(accepted,len(reps)));total_lifts+=accepted
        exemplar_laws.setdefault(pattern,{X:F(count,accepted) for X,count in histogram.items()})
    assert tangents==len(sites)
    uniform=defaultdict(F)
    for pattern,law in exemplar_laws.items():
        weight=pp[pattern[:2]]*qq[pattern[2:]]
        assert weight==F(len(grouped[pattern]),len(sites))
        for X,mass in law.items():uniform[X]+=weight*mass
    assert set(uniform)==set(sites) and set(uniform.values())=={F(1,len(sites))}
    return dict(n=n,p_reference=p,q_reference=q,unit_sites=len(sites),
        local_counts_p=[cp[c] for c in CATEGORIES],local_counts_q=[cq[c] for c in CATEGORIES],
        all_correct_16_seed_probability=str(good),projective=projective_report,
        class_sizes=[len(grouped[a+b]) for a in CATEGORIES for b in CATEGORIES],
        conic_calls=len(sites)*len(reps),accepted_lifts=total_lifts,outcomes=dict(outcomes),
        basepoint_tangent_returns=tangents,mixed_infinity_accepted=mixed_accepted,
        minimum_acceptance=str(min_accept),lifts_per_X=16,weighted_uniform_law=True)


def gate(j):return min(F(1),F(6,1<<j))


def computed_categories(ell):
    """Only called after the actual arithmetic branch discovers the prime."""
    eps=1 if ell%4==1 else -1
    return {(i,j):F(ell-2-i*eps-j-i*j,4*(ell-2)) for i,j in CATEGORIES}


class CategoryGate:
    def __init__(self,n,component):
        self.n=n;self.component=component;self.J=n.bit_length()-1;self.D=1<<self.J
        self.uniform={c:F(1,4) for c in CATEGORIES};self.cache={};self.field_access=0

    def branch(self,ticket):
        U=F(ticket,self.D);searches=0
        if self.component=='larger':
            if U>gate(isqrt(self.n).bit_length()-1):
                return self.uniform,dict(searched=False,residual=False,divisions=0)
            bound=isqrt(self.n)
        else:
            Jsmall=isqrt(self.n).bit_length()-1
            j=max(j for j in range(Jsmall+1) if U<=gate(j))
            bound=min(isqrt(self.n),(1<<(j+1))-1)
        p=None
        for d in range(3,bound+1,2):
            searches+=1
            if self.n%d==0:p=d;break
        if p is None:return self.uniform,dict(searched=True,residual=False,divisions=searches)
        ell=p if self.component=='smaller' else self.n//p
        g=gate(ell.bit_length()-1)
        if U>g:return self.uniform,dict(searched=True,residual=False,divisions=searches)
        if ell not in self.cache:
            self.cache[ell]=computed_categories(ell);self.field_access+=1
        true=self.cache[ell];law={c:(true[c]-(1-g)*F(1,4))/g for c in CATEGORIES}
        assert min(law.values())>=0 and sum(law.values())==1
        return law,dict(searched=True,residual=True,divisions=searches,prime=ell)


def category_controls():
    reports=[];tickets=0
    for n,p,q in ((143,11,13),(221,13,17)):
        aggregate=[]
        for component,reference in (('smaller',p),('larger',q)):
            target,_=reference_categories(reference);model=CategoryGate(n,component)
            total={c:F() for c in CATEGORIES};residual=searched=divisions=0
            for ticket in range(1,model.D+1):
                before=model.field_access;law,meta=model.branch(ticket)
                assert meta['residual']==(F(ticket,model.D)<=gate(reference.bit_length()-1))
                if not meta['residual']:assert before==model.field_access
                else:assert meta['prime']==reference
                for c,mass in law.items():total[c]+=mass/model.D
                residual+=meta['residual'];searched+=meta['searched'];divisions+=meta['divisions']
            assert total==target and model.field_access==1
            aggregate.append(total);tickets+=model.D
            reports.append(dict(n=n,component=component,tickets=model.D,residual=residual,
                search_tickets=searched,trial_divisions=divisions,
                residual_probability=str(F(residual,model.D)),exact_match=True))
        for a in CATEGORIES:
            for b in CATEGORIES:
                literal=sum(local_category(p,x)==a and local_category(q,x)==b
                            for x in range(n) if unit(n,x*(x+1)))
                assert aggregate[0][a]*aggregate[1][b]==F(literal,(p-2)*(q-2))
    return dict(cases=reports,total_tickets=tickets,independent_native_product_exact=True)


if __name__=='__main__':
    print(json.dumps(dict(conics=[conic_census(143,11,13),conic_census(221,13,17)],
                         category_gates=category_controls()),indent=2,sort_keys=True))
