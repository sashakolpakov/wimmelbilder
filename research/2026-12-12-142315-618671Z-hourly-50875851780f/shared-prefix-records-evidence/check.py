from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import factorial, gcd, isqrt, lcm
import json


def firsts(order, ceilings):
    return tuple(next(x for x in order if x<=k) for k in ceilings)


def recursive(top, base):
    if top < base:
        raise ValueError("invalid population")
    outcomes=Counter()
    for j in range(1,top+1):
        if j<=base:
            outcomes[(j,)*(top-base+1)]+=Q(1,top)
        else:
            for prefix,p in recursive(j-1,base).items():
                outcomes[prefix+(j,)*(top-j+1)]+=p/top
    return outcomes


joint = record = disagreements = tied = 0
for m in range(2,8):
    orders=list(permutations(range(1,m+1)))
    for base in range(1,m+1):
        ceilings=range(base,m+1)
        counts=Counter(firsts(p,ceilings) for p in orders)
        law={x:Q(v,len(orders)) for x,v in counts.items()}
        assert recursive(m,base)==law
        assert sum(p*len(set(s)) for s,p in law.items())==1+sum(Q(1,r) for r in range(base+1,m+1))
        for i in range(len(ceilings)):
            for j in range(i,len(ceilings)):
                diff=sum(p for s,p in law.items() if s[i]!=s[j])
                assert diff==1-Q(base+i,base+j)
                disagreements+=1
        joint+=len(counts)
        record+=1
for widths in ((2,2,1),(1,3,2)):
    ends=[]; m=0
    for w in widths:
        m+=w
        ends.append(m)
    for j in range(1,len(ends)):
        for x in range(ends[j-1]+1,ends[j]+1):
            cnt=sum(x in firsts(p,ends) for p in permutations(range(1,m+1)))
            assert Q(cnt,factorial(m))==Q(1,ends[j])
            tied+=1


def physical(modulus):
    W,B,t=10081,96,101
    h=t*t-W
    G=isqrt(h)
    M=lcm(2,modulus)
    F=(4*B+M*isqrt(W)-1)//(M*isqrt(W))+2
    R=(1+G)*F
    witnesses=Counter()
    for w in range(W,W+B+1):
        if w%M!=1 or isqrt(w)**2==w:
            continue
        witnesses[w] = sum(1 for d in range(1,isqrt(w)+1) if w%d==0 and d+w//d<=2*t)
    mass=Counter()
    for d in range(t-G,t+1):
        if gcd(d,M)!=1:
            continue
        lo=max(d+1,(W+d-1)//d)
        e0=lo+(pow(d,-1,M)-lo)%M
        for i in range(F):
            e=e0+i*M
            w=d*e
            if w<=W+B and d+e<=2*t and isqrt(w)**2!=w:
                mass[w]+=Q(1,R*witnesses[w])
    assert set(mass)=={w for w,c in witnesses.items() if c}
    assert all(p==Q(1,R) for p in mass.values())
    def weight(w):
        return (2,-1,3)[min((w-W)//32,2)]
    mean=sum(weight(w)*p*R for w,p in mass.items())
    var=sum((R*weight(w))**2*p for w,p in mass.items())-mean**2
    assert mean==sum(weight(w) for w in mass)
    assert var==R*sum(weight(w)**2 for w in mass)-mean**2
    return dict(modulus=modulus,R=R,population=len(mass),mean=int(mean),variance=int(var))


print(json.dumps(dict(joint_transcripts=joint, record_checks=record,
                      disagreement_checks=disagreements, tied_labels=tied,
                      physical=[physical(1),physical(3)]),sort_keys=True,indent=2))
