"""Blind public forecasts and exact scoring on the compact wide multiplier law."""
from bisect import bisect_right, bisect_left
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
from random import Random
from statistics import median
import json
from flint import fmpz

A = 9867
BASE = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
METHODS = ["sqrt", "sqrt_plus_E", "quarter", "midpoint", "three_quarters",
           "grid_median", "best_public_population"]

def ceildiv(x,y):
    return -(-x//y)

def rng_for(h,split,i,role):
    payload=f"compact-predictors:20261212:{h}:{split}:{i}:{role}".encode()
    return Random(int.from_bytes(sha256(payload).digest(),"big"))

def prime_between(rng,lo,hi,excludes=()):
    while True:
        a=rng.randint(lo,hi)
        if a not in excludes and fmpz(a).is_prime():
            return a

def generate_public(n,rng):
    ps=BASE.copy()
    D=prod(ps)
    T=int(fmpz(n*n).root(3))
    for p in ps:
        if n%p==0:
            return None,p
    while D*D<A*A*n:
        R=min(D//(2*A*A),T//D)
        if R<4:
            raise ValueError("below asymptotic generation range")
        r=prime_between(rng,(R+1)//2,R,ps)
        if n%r==0:
            return None,r
        D*=r
        ps.append(r)
        assert D<=T
    t=n//2
    W=99*t*t//100
    B=t*t//200
    ell=prime_between(rng,ceildiv(W,n*D),(W+B)//(n*D),ps)
    if n%ell==0:
        return None,ell
    k=D*ell
    assert W<=n*k<=W+B and n*k< (t+1)**2
    return ps+[ell],None

def list_k(primes):
    divs=[1]
    for p in primes:
        divs.extend([p*d for d in divs])
    return sorted(divs)

def interval(n,X):
    return max(X,ceildiv(n,2*X-1)),isqrt(n)

def virtual_prediction(w,ds,x):
    # At b separated from sqrt(w)/x the half-sum increases along either side.
    j=bisect_right(ds,isqrt(w)//x)
    near=ds[max(0,j-1):min(j+1,len(ds))]
    numer,denom=min(((x*b)**2+w,2*x*b) for b in near) if len(near)==1 else (0,1)
    if len(near)>1:
        d0,d1=(x*b for b in near)
        d=d0 if d0*d1>=w else d1
        numer,denom=d*d+w,2*d
    return (2*numer+denom)//(2*denom)

def coalesce(intervals):
    out=[]
    for a,b in intervals:
        if a>b:
            continue
        if out and a<=out[-1][1]+1:
            out[-1]=(out[-1][0],max(b,out[-1][1]))
        else:
            out.append((a,b))
    return out

def sublevel(w,ds,domain,T,strict=False):
    # J_x<=T iff some integer bx lies between the two quadratic roots.
    if T<=0:
        return []
    discriminant=T*T-w-int(strict)
    if discriminant<0:
        return []
    t=isqrt(discriminant)
    d_lo,d_hi=T-t,T+t
    x_lo,x_hi=domain
    start=bisect_left(ds,ceildiv(d_lo,x_hi))
    end=bisect_right(ds,d_hi//x_lo)
    return coalesce((max(x_lo,ceildiv(d_lo,b)),min(x_hi,d_hi//b))
                    for b in reversed(ds[start:end]))

def count(parts):
    return sum(b-a+1 for a,b in parts)

def in_parts(x,parts):
    return any(a<=x<=b for a,b in parts)

def public_predictions(n,ps,h):
    X=1<<h
    ds=list_k(ps)
    w=n*ds[-1]
    lo,hi=interval(n,X)
    E=isqrt(isqrt(n**3))
    root=isqrt(w)
    def x_at(j,num):
        return lo+(hi-lo)*j//num
    ys=[root,root+E]
    ys.extend(virtual_prediction(w,ds,x_at(j,4)) for j in (1,2,3))
    grid=[virtual_prediction(w,ds,x_at(2*i+1,258)) for i in range(129)]
    ys.append(sorted(grid)[64])
    candidates=set(ys)
    candidates.update(z+offset for z in grid for offset in (-E,0,E))
    def sub_count(y):
        return count(sublevel(w,ds,(lo,hi),y+E))-count(sublevel(w,ds,(lo,hi),y-E,True))
    sizes={y:sub_count(y) for y in candidates}
    ys.append(max(candidates,key=lambda y:(sizes[y],-y)))
    virtual_list=[virtual_prediction(w,ds,x_at(2*i+1,16)) for i in range(8)]
    contiguous=[root+(2*i+1)*E for i in range(8)]
    return w,ds,(lo,hi),E,ys,[sizes[y] for y in ys],virtual_list,contiguous

def reference(n,p,q,ds):
    # Enumerate the full unordered factor pairs with the true native factors.
    w=n*ds[-1]
    root=isqrt(w)
    best=n*ds[-1]+1
    for v in (1,p,q,n):
        for b in ds[:bisect_right(ds,root//v)]:
            d=v*b
            best=min(best,(d+w//d)//2)
    return best

def small_audit():
    tested=0
    for p,q in combinations((17,19,23,29,31),2):
        n=p*q
        dom=interval(n,16)
        for k in range(1,76,2):
            w=n*k
            if isqrt(w)**2==w:continue
            ds=[d for d in range(1,k+1) if k%d==0]
            for y in [isqrt(w),isqrt(w)+1,isqrt(w)+3]+[virtual_prediction(w,ds,x) for x in dom]:
                for E in (0,1,3):
                    upper=sublevel(w,ds,dom,y+E)
                    lower=sublevel(w,ds,dom,y-E,True)
                    oracle={x for x in range(dom[0],dom[1]+1)
                            if abs(min(Fraction((x*b)**2+w,2*x*b) for b in ds)-y)<=E}
                    got={x for x in range(dom[0],dom[1]+1) if in_parts(x,upper) and not in_parts(x,lower)}
                    assert got==oracle
                    tested+=1
    return tested

def one(h,split,i):
    X=1<<h
    rng=rng_for(h,split,i,"native")
    p=prime_between(rng,X,2*X-1)
    q=prime_between(rng,X,2*X-1,[p])
    p,q=sorted((p,q))
    n=p*q
    ps,exit_factor=generate_public(n,rng_for(h,split,i,"front"))
    if exit_factor is not None:
        return {"i":i,"n":n,"p":p,"q":q,"factor_exit":exit_factor}
    # The following call is the entire predictor-facing data path.
    w,ds,dom,E,ys,sizes,vlist,clist=public_predictions(n,ps,h)
    J=reference(n,p,q,ds)
    assert J<=n//2 and J==virtual_prediction(w,ds,p)
    hits=[]
    for y in ys:
        upper=sublevel(w,ds,dom,y+E)
        lower=sublevel(w,ds,dom,y-E,True)
        hit=abs(y-J)<=E
        assert (in_parts(p,upper) and not in_parts(p,lower))==hit
        hits.append(hit)
    return dict(i=i,n=n,p=p,q=q,k_primes=ps,w=w,E=E,root=isqrt(w),J=J,
                possible_x=dom[1]-dom[0]+1,ys=ys,sizes=sizes,hits=hits,
                virtual8=any(abs(y-J)<=E for y in vlist),root8=any(abs(y-J)<=E for y in clist))

def summarize(rows):
    kept=[r for r in rows if "hits" in r]
    records={}
    for m,name in enumerate(METHODS):
        def rel(r):return abs(r['ys'][m]-r['J'])/r['root']
        hit=sum(r['hits'][m] for r in kept)
        records[name]=dict(hits=hit,mean_rel=sum(map(rel,kept))/len(kept),
            median_error_ratio=median(abs(r['ys'][m]-r['J'])/max(1,r['J']-r['root']) for r in kept),
            mean_integer_hit=sum(r['sizes'][m]/r['possible_x'] for r in kept)/len(kept))
    return dict(n=len(kept),exits=len(rows)-len(kept),methods=records,
                virtual8=sum(r['virtual8'] for r in kept),root8=sum(r['root8'] for r in kept))

def main():
    rows={}
    summary={"small_exact_checks":small_audit(),"strata":{}}
    for h in (52,64,78):
        by={}
        for split,size in (('calibration',48),('heldout',256)):
            data=[one(h,split,i) for i in range(size)]
            rows[f'{h}-{split}']=data
            by[split]=summarize(data)
        chosen=min(METHODS,key=lambda z:(-by['calibration']['methods'][z]['hits'],by['calibration']['methods'][z]['mean_rel']))
        by['calibrated']=chosen
        freq=Counter(r[key] for split in ('calibration','heldout') for r in rows[f'{h}-{split}'] for key in ('p','q'))
        by['reused_prime_count']=sum(n>1 for n in freq.values())
        assert len({r['n'] for split in ('calibration','heldout') for r in rows[f'{h}-{split}']})==304
        summary['strata'][h]=by
    bundle={"protocol":sha256(Path("protocol.md").read_bytes()).hexdigest(),"summary":summary,"rows":rows}
    print(json.dumps(bundle,sort_keys=True,separators=(',',':')))

if __name__=='__main__':main()
