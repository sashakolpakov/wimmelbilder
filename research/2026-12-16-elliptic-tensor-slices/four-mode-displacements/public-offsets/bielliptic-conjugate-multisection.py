"""Three searches of the same certified union of one-sided elliptic sections."""
import argparse
import hashlib
from itertools import product
import json
from math import gcd
from pathlib import Path
import runpy
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
BASE=runpy.run_path(str(HERE/'bielliptic-prescribed-row.py'))
LIFT=runpy.run_path(str(HERE/'bielliptic-conjugate-opposite.py'))
THETA=runpy.run_path(str(HERE/'bielliptic-theta.py'))


def root_certificate(n,d,xs):
    """Guard squarefreeness at both primes, including all conjugate cross terms."""
    mod=fmpz(n)
    for j,(a,b) in xs.items():
        values=[(j,2*b)]
        for i in range(1,j):
            if i in xs:
                u,v=xs[i]
                for w in (b-v,b+v):
                    values.append((i,((a-u)**2-d*w*w)%mod))
        acc=fmpz(1)
        for _,v in values:
            acc=acc*v%mod
        if gcd(acc,n)!=1:
            for i,v in values:
                g=gcd(v,n)
                if g!=1:
                    return dict(i=i,j=j,gcd=str(g))
    return None


def polynomial(n,d,xs):
    ring=fmpz_mod_poly_ctx(n)
    rows=[ring([int((a*a-d*b*b)%n),int(-2*a%n),1]) for a,b in xs.values()]
    if not rows:
        return ring([1])
    while len(rows)>1:
        rows=[rows[i]*rows[i+1] for i in range(0,len(rows)-1,2)]+(rows[-1:] if len(rows)%2 else [])
    return rows[0]


def curve_lanes(n,cfg,wide,narrow):
    h,k,d=(int(cfg[key]) for key in ('h','k','D'))
    e1=((k*k-2*h-d)%n,(h*h+2*h*d)%n,(-h*h*d)%n)
    limits=[wide,wide,*narrow[2:]]
    curves=[(e1,(h,k*h%n)),(tuple(map(int,cfg['e2'])),tuple(map(int,cfg['starts'][0])))]
    for lane in range(2,4):
        for retry in range(100):
            a,x,y=(BASE['uniform'](n,f'multisection/{lane}/{retry}/{tag}') for tag in ('a','x','y'))
            b=(y*y-x*x*x-a*x)%n
            v=gcd(6*x*y*(4*a**3+27*b*b),n)
            if 1<v<n:
                return [],[dict(lane=lane,setup_factor=str(v))]
            if v==1:
                curves.append(((0,a,b),(x,y)))
                break
        else:
            raise ArithmeticError('singular curve menu')
    guards,lanes=[],[]
    for i,((curve,start),limit) in enumerate(zip(curves,limits)):
        values,guard=THETA['abscissas'](n,curve,start,limit)
        if guard:
            guards.append(dict(lane=i,guard=guard))
        lanes.append(values)
    return lanes,guards


def evaluate(n,d,xs,poly,lanes):
    mod=fmpz(n)
    positions=list(product(*(range(len(lane)) for lane in lanes)))
    sites=[sum(lane[i] for lane,i in zip(lanes,pos))%n for pos in positions]
    for offset in range(0,len(sites),64):
        block=sites[offset:offset+64]
        values=poly.multipoint_evaluate(block)
        z=fmpz(1)
        for v in values:
            z=z*int(v)%mod
        if gcd(z,n)!=1:
            for j,(site,val) in enumerate(zip(block,values)):
                if gcd(int(val),n)==1:
                    continue
                for m,(a,b) in xs.items():
                    g=gcd((site-a)**2-d*b*b,n)
                    if 1<g<n:
                        return dict(tested=offset+len(block),hit=dict(factor=str(g),m=m,
                                    indices=[i+2 for i in positions[offset+j]],T=str(site)))
    return dict(tested=len(sites),hit=None)


def solve(n,small):
    tic=process_time()
    cfg=BASE['setup'](n)
    if 'factor' in cfg:
        return dict(n=str(n),setup=cfg)
    d=cfg['D']
    cap,wide,narrow=(256,64,(8,8,8,8)) if small else (128,32,(8,8,4,4))
    xs,guard=LIFT['multiples'](n,cfg,cap)
    row=dict(n=str(n),D=d,targets=len(xs),target_ladder_guard=guard)
    row['certificate_guard']=root_certificate(n,d,xs)
    poly=polynomial(n,d,xs)
    row['certified_degree']=poly.degree() if row['certificate_guard'] is None else None
    row['prep_cpu']=process_time()-tic
    tic=process_time()
    lanes,row['curve_guards']=curve_lanes(n,cfg,wide,narrow)
    row['curve_prep_cpu']=process_time()-tic
    if lanes:
        for name,table in [('two',lanes[:2]),('four',[v[:s] for v,s in zip(lanes,narrow)])]:
            tic=process_time()
            row[name]=evaluate(n,d,xs,poly,table)
            row[name]['cpu']=process_time()-tic
    tic=process_time()
    public=[[BASE['uniform'](n,f'multisection/scalar/{i}/{j}') for j in range(2,s+2)]
            for i,s in enumerate(narrow)]
    row['scalar']=evaluate(n,d,xs,poly,public)
    row['scalar']['cpu']=process_time()-tic
    return row


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('panel',choices=['holdout','hard','known','matched'])
    panel=ap.parse_args().panel
    inputs,input_hash=BASE['inputs'](panel)
    sig=hashlib.sha256((HERE/'bielliptic-conjugate-multisection-protocol.md').read_bytes()).hexdigest()
    with (HERE/f'bielliptic-conjugate-multisection-{panel}.jsonl').open('w') as out:
        for name,n in inputs:
            row=solve(n,panel=='holdout')
            row.update(name=name,panel=panel,protocol_sha256=sig,input_sha256=input_hash)
            print(json.dumps(row,separators=(',',':')),file=out,flush=True)
