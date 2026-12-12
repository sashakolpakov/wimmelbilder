"""Independent exhaustive selected-output checks; exact integer arithmetic."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd,prod
import json


def factors(n):
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0:n//=p;e+=1
            out.append((p,e))
        p+=1
    if n>1:out.append((n,1))
    return out


def units(n):return [0] if n==1 else [u for u in range(n) if gcd(u,n)==1]

def chi(x,p):
    x%=p
    return 0 if not x else (1 if pow(x,(p-1)//2,p)==1 else -1)


def valuation(x,p,e):
    v=0
    while v<e and x%p==0:x//=p;v+=1
    return v


def obs(z1,z2):return (z1,z2,z1-z2+1,z1*z2+1,z1-z2)


def case(n,b):
    fs=factors(n);us=units(n);phi=len(us)
    us_by={prod(p**e for i,(p,e) in enumerate(fs) if mask>>i&1):None for mask in range(1<<len(fs))}
    us_by={d:units(d) for d in us_by}
    wf_cache={};haar=defaultdict(Counter);hist=Counter();zero_hist=Counter();lifts=defaultdict(Counter)
    total=0;base_states=0;compatible_v_pairs=0;undefined_mass=0
    for A,B,U in product(range(n),range(n),us):
        t1=U;t2=U*U%n
        z1=(t1*t1+A*t1+B)%n;z2=(t2*t2+A*t2+B)%n
        zs=(z1,z2);gs=[prod(p**e for p,e in fs if z%p==0) for z in zs]
        flag=prod(p**e for p,e in fs if any(z%p==0 for z in zs));C=n//flag
        allowed=[[v for v in us if (z*v*v-b)%(n//g)==0] for z,g in zip(zs,gs)]
        wcounts=[len(us_by[n//g]) for g in gs]
        mass=prod(len(vs)*wc for vs,wc in zip(allowed,wcounts))
        likelihood=prod(1+chi(b,p)*chi(z,p) for z in zs for p,e in fs)
        assert mass==phi**2*likelihood
        base_states+=1;total+=mass
        key=tuple(tuple(valuation(x,p,e) for x in obs(z1,z2)) for p,e in fs)
        hist[key]+=mass
        zero_hist[(gcd(z1,n),gcd(z2,n))]+=mass
        if len(fs)==1:
            p,e=fs[0];lifts[(A%p,B%p,U%p)][mass//phi**2]+=1
        if not mass:continue
        compatible_v_pairs+=len(allowed[0])*len(allowed[1])
        if C==1:
            undefined_mass+=mass
            continue
        assert gcd(z1*z2,C)==1
        wfs=[]
        for g in gs:
            ck=(flag,g,b%g)
            if ck not in wf_cache:wf_cache[ck]=[w for w in us_by[flag] if w%g==b%g]
            wfs.append(wf_cache[ck])
            assert len(wfs[-1])*len(us_by[C])==len(us_by[n//g])
        local_count=0
        for v1,v2 in product(*allowed):
            T=pow(v1,-1,C)*pow(v2,2,C)%C
            Z=pow(z1,-1,C)*pow(z2,2,C)%C
            assert Z==b*pow(T,-2,C)%C
            for w1,w2 in product(*wfs):
                named=(flag,gcd(z1,n),gcd(z2,n),A%flag,B%flag,U%flag,
                       v1%flag,v2%flag,w1,w2,U%C)
                weight=len(us_by[C])**2
                haar[named][T]+=weight;local_count+=weight
        assert local_count==mass
    assert total>0
    for named,counts in haar.items():
        C=n//named[0]
        assert set(counts)==set(us_by[C]) and len(set(counts.values()))==1
    if len(fs)==1:
        p,e=fs[0]
        assert all(len(c)==1 and sum(c.values())==p**(3*(e-1)) for c in lifts.values())
    for j,D in [(2,1),(3,2)]:
        for i,(p,e) in enumerate(fs):
            prob=Q(sum(w for key,w in hist.items() if key[i][j]>=1),total)
            assert prob<=Q(2*D,p-1)
    for i,(p,e) in enumerate(fs):
        for j in (0,1):
            assert set(v for v in range(e+1) if sum(w for key,w in hist.items() if key[i][j]==v))==set(range(e+1))
    result={'n':n,'target':b,'base_states':base_states,'compatible_V_pairs':compatible_v_pairs,
            'full_transcript_mass':total,'conditional_Haar_tables':len(haar),
            'undefined_complement_probability':str(Q(undefined_mass,total)),
            'joint_zero_gcds':{str(k):str(Q(v,total)) for k,v in zero_hist.items() if v},
            'valuation_observable_order':['z1','z2','z1-z2+1','z1*z2+1','z1-z2'],
            'joint_valuations':{str(k):str(Q(v,total)) for k,v in hist.items() if v}}
    return result,hist,total


def weight(p,h):return Q(1+(p-1)*2**(h-1),p)

def order(u,p):
    v=1
    for r in range(1,p):
        v=v*u%p
        if v==1:return r
    raise AssertionError

def contrast(p,k):
    total=equal=Q(0)
    for u in range(1,p):
        r=order(u,p);hs=[sum(i%r==a for i in range(k)) for a in range(min(k,r))]
        W=prod(weight(p,h) for h in hs);total+=W
        if r==1:equal+=W;continue
        distributions=[]
        for h in hs[:2]:
            raw=[(1+chi(z,p))**h for z in range(p)];den=sum(raw)
            distributions.append([Q(x,den) for x in raw])
        direct=sum(a*b for a,b in zip(*distributions))
        z0,z1=(d[0] for d in distributions)
        assert direct==z0*z1+Q(2,p-1)*(1-z0)*(1-z1)
        equal+=W*direct
    return equal/total


def main():
    rows=[];private={}
    for n in (3,5,7,9,13,25,35):
        for b in (1,2):
            row,hist,total=case(n,b);rows.append(row);private[n,b]=(hist,total)
    for b in (1,2):
        h35,t35=private[35,b];h5,t5=private[5,b];h7,t7=private[7,b]
        assert t35==t5*t7
        for a,bkey in product(h5,h7):
            assert Q(h35[(a[0],bkey[0])],t35)==Q(h5[a],t5)*Q(h7[bkey],t7)
    # Explicit preservation of the readings but change of an inhomogeneous flag.
    p=7;U=2;A=5;B=1;v1=1;v2=2;g=2;t1=U;t2=U*U%p
    z1=(t1*t1+A*t1+B)%p;z2=(t2*t2+A*t2+B)%p
    AA=(g*g*A-(1-g*g)*(t1+t2))%p;BB=(g*g*B+(1-g*g)*t1*t2)%p
    zz1=(t1*t1+AA*t1+BB)%p;zz2=(t2*t2+AA*t2+BB)%p
    vv1=v1*pow(g,-1,p)%p;vv2=v2*pow(g,-1,p)%p
    assert z1*v1*v1%p==z2*v2*v2%p==zz1*vv1*vv1%p==zz2*vv2*vv2%p==1
    assert (z1-z2+1)%p==0 and (zz1-zz2+1)%p!=0
    checks=[{'p':p,'k':k,'equal_evaluations':str(contrast(p,k))} for p in (3,5,7,11,13) for k in (2,3,4,8)]
    split=[]
    for p,q in ((5,7),(5,11),(7,11),(7,13)):
        n=p*q;k=(2*n).bit_length();a=contrast(p,k);b=contrast(q,k)
        split.append({'n':n,'k':k,'local_equal_probabilities':[str(a),str(b)],
                      'different_field_flags_split':str(a*(1-b)+(1-a)*b)})
    out={'cases':rows,'literal_base_states':sum(x['base_states'] for x in rows),
         'conditional_Haar_tables':sum(x['conditional_Haar_tables'] for x in rows),
         'inhomogeneous_counterexample':{'p':7,'before':[A,B,z1,z2,v1,v2],
                                         'after':[AA,BB,zz1,zz2,vv1,vv2]},
         'evaluation_contrasts':checks,'two_evaluation_splits':split}
    print(json.dumps(out,sort_keys=True,indent=2))

if __name__=='__main__':main()
