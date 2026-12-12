"""Reproducible public policies and a separate known-prime grader."""
import json
from collections import Counter, defaultdict
from math import gcd,log2,prod
from random import Random
from statistics import mean,median
from flint import fmpz

NAMES=('pow2','pow5','euler2','U(1,-1)','V(3,1)')
OFFSETS=(2,5,1,1,3)
SMALL=prod(p for p in range(2,98) if fmpz(p).is_prime())


def prime(rng,low,high):
    while True:
        k=rng.randrange(low,high)
        if fmpz(k).is_prime():
            return k


def lucas(n,P,Q,m):
    # Fast doubling U_{2j}, U_{2j+1}, with U_0=0, U_1=1.
    a,b=0,1
    for bit in bin(n)[2:]:
        even=a*(2*b-P*a)%m
        odd=(b*b-Q*a*a)%m
        a,b=(even,odd) if bit=='0' else (odd,(P*odd-Q*even)%m)
    return a,(2*b-P*a)%m


def public(n):
    m=n*n
    return [divmod(x,n) for x in (pow(2,n,m),pow(5,n,m),pow(2,(n-1)//2,m),
                                 lucas(n,1,-1,m)[0],lucas(n,3,1,m)[1])]


def like_digit(rng,x,n):
    if not x:
        return 0
    low=1<<(x.bit_length()-1)
    high=min(n,2*low)
    start=low+(x-low)%24
    return start+24*rng.randrange((high-1-start)//24+1)


def controls(n,observed,rng):
    return [(like_digit(rng,hi,n),like_digit(rng,lo,n)) for hi,lo in observed]


def usable(n,digits):
    rows=[]
    exits=[]
    for name,offset,(hi,lo) in zip(NAMES,OFFSETS,digits):
        for typ,x in (('lift',hi*n+lo),('high',hi),('low',lo)):
            for off in (0,offset):
                v=abs(x-off)
                if v<=1:
                    continue
                g=gcd(v,n)
                if 1<g<n:
                    exits.append((name,typ,off,g))
                if g==1:
                    rows.append((name,typ,off,v))
    return rows,exits


def strip(g):
    common=gcd(g,SMALL)
    while common>1:
        g//=common
        common=gcd(g,common)
    return g


def grade(p,q,rows):
    n=p*q
    scale=log2(n)/4
    per_rule=defaultdict(float)
    best=[(-1,None),(-1,None)]
    for z in (p,q):
        target=[z*z+j*z+1 for j in (-1,0,1)]
        record=[[(-1,None) for j in target] for s in range(2)]
        for name,typ,off,v in rows:
            inv=1/(2*log2(v))
            for j,t in enumerate(target):
                g=gcd(t,v)
                for s,u in enumerate((g,strip(g))):
                    score=log2(u)**2*inv
                    if not s:
                        per_rule[name]=max(per_rule[name],score/scale)
                    if score>record[s][j][0]:
                        record[s][j]=(score,(name,typ,off,v,g,u))
        for s,partition in enumerate(record):
            val=sum(gain for gain,row in partition)/scale
            if val>best[s][0]:
                best[s]=(val,[z,[row for gain,row in partition]])
    return best,per_rule


def main():
    # Recurrence controls at prime and composite moduli.
    for m in (7,35,121):
        for P,Q in ((1,-1),(3,1)):
            u,v=0,1
            for k in range(26):
                assert lucas(k,P,Q,m)==(u%m,(2*v-P*u)%m)
                u,v=v,(P*v-Q*u)%m
    parents=Random(202612121148)
    ref=Random(202612121149)
    out={}
    for h in (20,36):
        results=[[[],[]],[[],[]]]
        top=[[(-1,None),(-1,None)],[(-1,None),(-1,None)]]
        rank=[[],[]]
        exits=[Counter(),Counter()]
        inputs_hit=[0,0]
        policies=[defaultdict(float),defaultdict(float)]
        crossings=[]
        for idx in range(192):
            p=prime(parents,1<<(h-1),5<<(h-3))
            q=prime(parents,7<<(h-3),1<<h)
            n=p*q
            seen=public(n)
            baseval=None
            panel=[[],[]]
            for repeat in range(32):
                arm=int(repeat>0)
                bank=controls(n,seen,ref) if arm else seen
                rows,hit=usable(n,bank)
                exits[arm].update(f'{r[0]}/{r[1]}/{r[2]}' for r in hit)
                inputs_hit[arm]+=bool(hit)
                gains,per_rule=grade(p,q,rows)
                for label,v in per_rule.items():
                    policies[arm][label]=max(policies[arm][label],v)
                if not arm:
                    baseval=[v for v,_ in gains]
                for s,(v,details) in enumerate(gains):
                    results[arm][s].append(v)
                    if v>top[arm][s][0]:
                        top[arm][s]=(v,dict(n=n,p=p,q=q,idx=idx,rep=repeat,detail=details))
                    if arm:
                        panel[s].append(v)
                    elif v>=1:
                        crossings.append(dict(n=n,s=s,value=v,details=details))
            for s in range(2):
                rank[s].append(sum((x>baseval[s])+0.5*(x==baseval[s]) for x in panel[s]))
        summary={}
        for arm,label in enumerate(('arithmetic','controls')):
            summary[label]=dict(banks=len(results[arm][0]),banks_with_direct_exit=inputs_hit[arm],
                              direct_exit_counts=exits[arm],best_single_rows=policies[arm])
            for s,typ in enumerate(('all','above97')):
                a=results[arm][s]
                summary[label][typ]=dict(mean=mean(a),median=median(a),maximum=top[arm][s],crossings=sum(x>=1 for x in a))
        summary['paired_ranks']=[dict(mean=mean(r),median=median(r),arithmetic_first=sum(x==0 for x in r))
                                 for r in rank]
        summary['arithmetic_crossings']=crossings
        out[h]=summary
    return out


if __name__=='__main__':
    print(json.dumps(main(),sort_keys=True,indent=2))
