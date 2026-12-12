"""Exact independent field/frame and cyclic-rectangle controls."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json

PRIMES=(2,3,5,7,11,13,17,19,23,29,31,43,61,97,127)

def center(x,m):
    x %= m
    return x-m if 2*x>m else x

def height(x):
    return max(1,abs(x))

def label(v,m):
    x,y=v
    return (1,y*pow(x,-1,m)%m) if x else (0,1)

def sites(v,m):
    return frozenset(((a*v[0])%m,(a*v[1])%m) for a in range(m))

def bin_id(x):
    if x==0:
        return 0,0
    return (1 if x>0 else -1),abs(x).bit_length()-1

counts=Counter(); maxima={}; summaries=[]
for m in PRIMES:
    generators=[(1,t) for t in range(m)]+[(0,1)]
    cache={}; max_ratio=F(); max_discrepancy=F()
    for v in generators:
        pointset=sites(v,m)
        nonzero=[(center(x,m),center(y,m)) for x,y in pointset if x or y]
        lam=min(height(x)*height(y) for x,y in nonzero)
        total=sum((F(1,height(x)*height(y)) for x,y in nonzero),F())
        bound=4*(1+2*m.bit_length())**2
        assert lam*total<=bound
        max_ratio=max(max_ratio,lam*total/bound)
        boxes={}
        for x,y in nonzero:
            bx,by=bin_id(x),bin_id(y)
            boxes.setdefault((bx,by),[]).append((x,y))
        for H in sorted(set((1,lam//2,lam-1))):
            if not 1<=H<lam:
                continue
            for (bx,by),pts in boxes.items():
                A=1 if bx[0]==0 else 1<<bx[1]
                B=1 if by[0]==0 else 1<<by[1]
                prod=A*B
                assert 4*prod>H
                assert len(pts)<=max(F(1),F(2*prod,H))
                mass=sum((F(1,height(x)*height(y)) for x,y in pts),F())
                assert mass<=F(4,H)
                counts['dyadic_box_thresholds']+=1
            counts['line_thresholds']+=1
        cache[v]=(pointset,total,lam)
        counts['projective_lines']+=1

    if m<=11:
        frames=(a for a in product(range(m),repeat=4) if (a[0]*a[3]-a[1]*a[2])%m)
    else:
        fs=set()
        for t in range(4):
            fs.add((1,t,0,1));fs.add((0,m-1,1,t))
            for u in range(4):
                fs.add((1,t,u,(1+u*t)%m))
        frames=sorted(fs)
    frame_count=0
    for a,b,c,d in frames:
        inv=pow((a*d-b*c)%m,-1,m)
        for v in generators:
            x=inv*(d*v[0]-b*v[1])%m
            y=inv*(-c*v[0]+a*v[1])%m
            key=label((x,y),m)
            image=frozenset(((a*r+b*s)%m,(c*r+d*s)%m) for r,s in cache[key][0])
            assert image==cache[v][0]
            counts['frame_line_preimages']+=1
        frame_count+=1
    counts['frames']+=frame_count

    if m<=11:
        for v in generators:
            orth=label((-v[1]%m,v[0]),m)
            weight=cache[orth][1]
            for sx,sy in product(range(m),repeat=2):
                points=[((x+sx)%m,(y+sy)%m) for x,y in cache[v][0]]
                for u,w in product(range(m+1),repeat=2):
                    hits=sum(x<u and y<w for x,y in points)
                    discrepancy=F(abs(m*hits-u*w),m*m)
                    assert discrepancy<=weight
                    max_discrepancy=max(max_discrepancy,discrepancy)
                    counts['cyclic_rectangles']+=1
    summaries.append(dict(prime=m,lines=len(generators),frames=frame_count,
                          largest_weighted_bound_ratio=str(max_ratio),
                          largest_rectangle_discrepancy=str(max_discrepancy) if m<=11 else None))
    maxima[m]=max_ratio

best=max(maxima,key=maxima.get)
print(json.dumps(dict(counts=dict(counts),fields=summaries,
                     largest_bound_ratio=dict(prime=best,ratio=str(maxima[best])),
                     zero_frequency='excluded',lines='homogeneous'),sort_keys=True,indent=2))
