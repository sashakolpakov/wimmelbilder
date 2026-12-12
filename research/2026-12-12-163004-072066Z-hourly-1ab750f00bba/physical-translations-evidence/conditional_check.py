from collections import Counter
from fractions import Fraction as F
from random import Random
import json
from conditional_shifts import cell,raw_increments,result

def grade(n,p,shifts,x,stats):
    pads=(53,59,61)
    s=(p-1)//2
    q=n//p
    baseline=tuple(t%m for t,m in zip(shifts,pads))
    weights=[3*abs(t)+3 for t in shifts]
    A=sum(weights)
    actual=Counter()
    graded_indices=[]
    owners=Counter()
    for j in range(s):
        U=(j+x)/(2*q*s)
        vals=[];mask=[]
        for i,(m,t) in enumerate(zip(pads,shifts)):
            z=m*(n-3*q)*U
            forward=(m*(n-3*q)*(U+F(t,m*n))).__floor__()-z.__floor__()
            vals.append(forward%m)
            if forward!=t:
                mask.append(i)
        key=tuple(vals)
        assert key==raw_increments(p,pads,shifts,x,j)
        actual[key]+=F(1,s)
        for i in mask:
            owners[i]+=1
        graded_indices.append((key,mask))
        stats['literal_indices']+=1
    if p>A:
        from_union=Counter()
        from_union[baseline]+=1-F(A,p)
        for i,(m,t,w) in enumerate(zip(pads,shifts,weights)):
            lo,hi,base,inv=cell(p,m,t,x)
            hits={((y-base)*inv)%s for y in range(lo,hi)}
            assert hits=={j for j,(_,mask) in enumerate(graded_indices) if i in mask}
            allowed=F(w,p)
            assert F(len(hits),s)<=allowed
            from_union[baseline]+=allowed-F(len(hits),s)
            for j in hits:
                key,mask=graded_indices[j]
                from_union[key]+=F(1,s*len(mask))
                from_union[baseline]+=F(1,s)*(1-F(1,len(mask)))
            stats['inverse_cells']+=1
        assert actual==from_union
        stats['full_envelope_histograms']+=1
    rr=Random(20261212+n+int(31*x)+sum(shifts))
    for _ in range(12):
        out,work=result(n,pads,shifts,x,rr)
        assert actual[out]>0
        stats.update(work)
        stats['samples']+=1
    stats['fixtures']+=1

counts=Counter()
for n,p in [(29*31,29),(37*41,37),(43*47,43),(47**3,47)]:
    for shifts in [(1,-1,2),(-1,1,-1),(20,-13,1)]:
        for x in [F(0),F(1,2),F(1,7),F(17,31)]:
            grade(n,p,shifts,x,counts)
print(json.dumps(dict(counts),sort_keys=True,indent=2))
