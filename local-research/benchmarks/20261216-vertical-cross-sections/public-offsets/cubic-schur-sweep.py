"""Only arithmetic input n. A product derivative checks all chart collisions."""
from itertools import combinations
from math import gcd
import json
from pathlib import Path
from runpy import run_path
import sys
from time import process_time
from flint import fmpz_mod_poly_ctx

BASE=run_path(str(Path(__file__).with_name('cubic-rank-cayley.py')))
WIDTH=512


def components(e1,e2,e3,n):
    hs=[0,0,1]
    for _ in range(WIDTH):
        hs.append((e1*hs[-1]-e2*hs[-2]+e3*hs[-3])%n)
    return [(hs[i+2],hs[i+1]) for i in range(1,WIDTH+1)]


def compare(n,e1,e2,e3,rank_g):
    start=process_time()
    points=components(e1,e2,e3,n)
    sats=[]
    finite=[]
    guards=[]
    mixed=False
    for i,(y,x) in enumerate(points,1):
        gx=gcd(n,x)
        if gx==n and gcd(n,y)==1:
            sats.append(i)
        elif gx==1:
            finite.append((i,y,x))
        else:
            mixed=True
            guards.extend(g for g in (gx,gcd(n,y)) if 1<g<n)
    def finish(hit,unique):
        return dict(rank_g=str(rank_g),h_guard=str(min(guards)) if guards else None,
                    hit=hit,unique_finite=unique,infinite=len(sats),mixed=mixed,
                    pair_count=WIDTH*(WIDTH-1)//2,cpu_s=process_time()-start)
    def entry(i,j,g):
        return dict(i=i,j=j,factor=str(g),raw_g=str(gcd(n,rank_g*g)))
    if mixed:
        for (i,(y,x)),(j,(v,u)) in combinations(enumerate(points,1),2):
            g=gcd(y*u-v*x,n)
            if 1<g<n: return finish(entry(i,j,g),None)
        return finish(None,None)
    # One batch inverse puts every finite chart on exactly the same affine line.
    prefix=[1]
    for i,y,x in finite: prefix.append(prefix[-1]*x%n)
    inv=pow(prefix[-1],-1,n)
    reps={}
    for pos in range(len(finite)-1,-1,-1):
        i,y,x=finite[pos]
        slope=y*inv*prefix[pos]%n
        reps[slope]=i
        inv=inv*x%n
    if len(reps)<2:
        return finish(None,len(reps))
    ctx=fmpz_mod_poly_ctx(n)
    vals=list(reps)
    factors=[ctx([-s,1]) for s in vals]
    while len(factors)>1:
        factors=[factors[i]*factors[i+1] if i+1<len(factors) else factors[i] for i in range(0,len(factors),2)]
    for s,d in zip(vals,factors[0].derivative().multipoint_evaluate(vals)):
        if gcd(int(d),n)==1:continue
        for t in vals:
            if t==s:continue
            g=gcd(s-t,n)
            if 1<g<n:
                i,j=sorted([reps[s],reps[t]])
                return finish(entry(i,j,g),len(reps))
        raise ArithmeticError('nonunit squarefree derivative without a residue collision')
    return finish(None,len(reps))


def run(n):
    b=BASE['run'](n)
    result=dict(n=str(n),cub=[],quadratic=[],base_cpu=b['cpu_s'])
    a=b['a']
    for row in b['cub']:
        t,u,v=map(int,row['z'])
        e1=(3*t+6*v)%n
        norm=BASE['norm3']
        e2=(norm((t+1,u,v),a)-norm((t-1,u,v),a)-2)//2%n
        e3=norm((t,u,v),a)%n
        result['cub'].append(compare(n,e1,e2,e3,int(row['rank2'])))
    for row in b['quadratic']:
        tr=int(row['trace'])
        disc=((tr-2)**2*(tr*tr-4))%n
        result['quadratic'].append(compare(n,(1+tr)%n,(1+tr)%n,1,gcd(n,disc)))
    return result


if __name__=='__main__':print(json.dumps(run(int(sys.argv[1])),separators=(',',':')))
