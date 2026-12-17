"""Four frozen scalar preparations / two j=0 quotient orbits. No factor keys in solve."""
import csv
import hashlib
import json
import math
import runpy
import sys
from pathlib import Path
from time import process_time, perf_counter
from flint import fmpz

here=Path(__file__).resolve().parent
shared=runpy.run_path(str(here/'two-cm-five-large-clocks.py'))
seed='n-only Hessian orbit/2026-12-16/v1'
steps=64
L=math.lcm(*range(1,257))

def draw(n,s,t):
    v=f'{seed}|{n}|{s}|{t}'.encode();return int.from_bytes(hashlib.shake_256(v).digest((n.bit_length()+7)//8+16),'big')%n

def factors(n,values):
    return sorted({d for v in values if 1<(d:=math.gcd(v,n))<n})

def orbit(n,s,m):
    x,y=draw(n,s,'x'),draw(n,s,'y');B=(y*y-x**3)%n;N=fmpz(n); guards=[];meta={'B':str(B),'x':str(x),'y':str(y),'prefixes':0,'guard_nonunits':0}
    def guard(tag,g):
        if g!=1:guards.append((tag,str(g)))
    for tag,v in [('x',x),('y',y),('6B',6*B)]:guard(tag,math.gcd(v,n))
    if not guards:
        (X,Z),ev=shared['ladder'](N,fmpz(x),fmpz(0),fmpz(B),m,audit=True)
        meta['prefixes']=m.bit_length()-1
        for i,g in ev:guard(f'prefix-{i}',g)
        guard('end-Z',int(Z.gcd(N)))
        U,V=(-1728*pow(X,3,N))%N,(B*pow(Z,3,N))%N
        values=[]
        for i in range(steps+1):
            g=int(V.gcd(N));guard(f'hessian-Z-{i}',g)
            values.append(int(U*pow(V,-1,N)%N) if g==1 else None)
            if i<steps:U,V=pow((6912*V-U)%N,3,N),27*(U*U%N)*V%N
    else:values=[None]*(steps+1)
    meta['guard_nonunits']=len(guards);meta['guard_proper']=factors(n,(int(g) for _,g in guards));meta['first_guard']=guards[:1];meta['first_proper']=next(([t,g] for t,g in guards if int(g)<n),None)
    meta['affine_hash']=hashlib.sha256(json.dumps(values,separators=(',',':')).encode()).hexdigest();meta['regular_positions']=sum(z is not None for z in values);return values,meta

def compare(n,xs,ys,self_list=False):
    N=fmpz(n);present=proper=global_hits=0;by_factor={};batch=[];prod=fmpz(1)
    def flush():
        nonlocal prod,proper,global_hits
        if prod.gcd(N)!=1:
            for i,j,v in batch:
                g=math.gcd(v,n)
                if g==n:global_hits+=1
                elif g>1:
                    proper+=1
                    if g not in by_factor:by_factor[g]={'first':[i,j],'value_left':str(xs[i]),'value_right':str(ys[j]),'cofactor':str(n//g),'occurrences':0}
                    by_factor[g]['occurrences']+=1
        batch.clear();prod=fmpz(1)
    for i,a in enumerate(xs):
        if a is None:continue
        for j in range(i+1 if self_list else 0,len(ys)):
            b=ys[j]
            if b is None:continue
            v=a-b;present+=1;prod=prod*v%N;batch.append((i,j,v))
            if len(batch)==256:flush()
    flush();return dict(compared=present,proper_cells=proper,whole_cells=global_hits,factors=by_factor)

def solve_one(label,cohort,n):
    out={'label':label,'cohort':cohort,'n':str(n),'bits':n.bit_length(),'arms':{}}
    for a,m in [('raw',1),('N2-1',n*n-1),('L256',L),('L256(N2-1)',L*(n*n-1))]:
        cpu=process_time();wall=perf_counter();locals_,data=zip(*(orbit(n,s,m) for s in (0,1)))
        out['arms'][a]={'scalar_bits':m.bit_length(),'sites':data,'cross':compare(n,*locals_),'within':[compare(n,j,j,True) for j in locals_],'cpu_seconds':process_time()-cpu,'wall_seconds':perf_counter()-wall}
    return out

def scan():
    audit=here/'../../cubic-reproducibility-audit'
    inputs=[]
    for label,n in (line.split('\t')[:2] for line in (here/'user-rsa-28-decimals.tsv').read_text().splitlines()):inputs.append((label,'hard',int(n)))
    for label,n in (line.split('\t')[:2] for line in (audit/'known-rsa/N.tsv').read_text().splitlines()):
        if label in ('row03','row25'):inputs.append((label,'historical RSA',int(n)))
    for item in json.loads((here/'class-prime-form-small-principal-inputs.json').read_text()):inputs.append((item['id'],'fresh balanced',int(item['n'])))
    for label,n in (line.split('\t')[:2] for line in (audit/'cm-control/small.tsv').read_text().splitlines()):inputs.append((label,'small known',int(n)))
    for e in (67,71,103,109):inputs.append((f'M{e}','named Mersenne',2**e-1))
    target=here/'elliptic-hessian-orbit-sealed.jsonl';protocol=hashlib.sha256((here/'elliptic-hessian-orbit-protocol.md').read_bytes()).hexdigest()
    with target.open('w') as f:
        for row in inputs:
            r=solve_one(*row);r['protocol_sha256']=protocol
            print(json.dumps(r,separators=(',',':')),file=f,flush=True)
            if row[1]=='hard':
                gs=set()
                for ar in r['arms'].values():
                    gs.update(ar['cross']['factors']);gs.update(k for v in ar['within'] for k in v['factors']);gs.update(g for v in ar['sites'] for g in v['guard_proper'])
                if gs:print('HARD SPLIT',row,sorted(gs),flush=True)
    print(target, len(inputs),flush=True)

if __name__=='__main__':scan()
