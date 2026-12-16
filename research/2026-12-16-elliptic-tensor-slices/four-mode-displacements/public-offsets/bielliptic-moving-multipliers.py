"""Use actual large public multipliers and adjacent points on both elliptic quotients."""
import argparse
import json
from math import gcd,isqrt
from pathlib import Path
from runpy import run_path
from time import process_time
from flint import fmpz

here=Path(__file__).resolve().parent
theta=run_path(str(here/'bielliptic-theta.py'))
Guard=theta['Guard']


def walk(n,coeff,P,M,depth,invert_c=None):
    timer=process_time()
    a,b,_=map(fmpz,coeff)
    P=tuple(map(fmpz,P))
    mod=fmpz(n)
    values=[];adds=0
    def unit(v):
        g=int(v.gcd(mod))
        if 1<g<n:
            raise Guard(str(g))
        return g==1
    def add(U,V):
        nonlocal adds
        adds+=1
        if U is None or V is None:
            return V if U is None else U
        x,y=U;u,v=V
        if x==u:
            unit(y-v)
            if not unit(y+v):
                return None
            assert y==v
            top,bottom=(3*x*x+2*a*x+b)%mod,2*y%mod
        else:
            top,bottom=(v-y)%mod,(u-x)%mod
        unit(bottom)
        slope=top*pow(bottom,-1,mod)%mod
        w=(slope*slope-x-u-a)%mod
        return w,(slope*(x-w)-y)%mod
    cur=P
    location=['binary',0]
    try:
        for j,bit in enumerate(bin(M)[3:],1):
            location=['binary',j]
            cur=add(cur,cur)
            if bit=='1':
                cur=add(cur,P)
        for i in range(1,depth+1):
            location=['offset',i]
            cur=add(cur,P)
            if cur is None or not unit(cur[0]):
                return dict(coords=values,guard=None,global_boundary=location,adds=adds,
                            cpu_s=round(process_time()-timer,6))
            x=cur[0]
            values.append(int(x if invert_c is None else invert_c*pow(x,-1,mod)%mod))
    except Guard as e:
        return dict(coords=values,guard=[*location,*e.args],global_boundary=None,adds=adds,
                    cpu_s=round(process_time()-timer,6))
    return dict(coords=values,guard=None,global_boundary=None,adds=adds,
                cpu_s=round(process_time()-timer,6))


def solve(name,n,depth):
    timer=process_time()
    row=dict(id=name,n=str(n),depth=depth,origins={})
    try:
        e1,e2,p0,qs=theta['models'](n)
    except Guard as error:
        return dict(**row,setup_guard=error.args,cpu_s=round(process_time()-timer,6))
    for tag,M in [('N',n),('N-isqrt',n-isqrt(n)),('N2-1',n*n-1)]:
        tapes=[walk(n,e1,p0,M,depth),*(walk(n,e2,q,M,depth,e1[2]) for q in qs)]
        vals=[tape.pop('coords') for tape in tapes]
        out=dict(walks=tapes, lengths=list(map(len,vals)))
        for i,arm in enumerate(('coupled','crossed'),1):
            rec=theta['compare'](n,vals[0],vals[i])
            if rec['witness']:
                w=rec['witness']
                # The shared compare routine reports positions with its original offset of two.
                w['offsets']=[int(v)-1 for v in w.pop('multipliers')]
            out[arm]=rec
        row['origins'][tag]=out
    return dict(**row,setup_guard=None,cpu_s=round(process_time()-timer,6))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('input',type=Path)
    parser.add_argument('depth',type=int)
    parser.add_argument('out',type=Path)
    parser.add_argument('--shard',type=int,default=0)
    parser.add_argument('--shards',type=int,default=1)
    args=parser.parse_args()
    with args.out.open('x') as out:
        for i,line in enumerate(args.input.read_text().splitlines()):
            if i%args.shards!=args.shard:
                continue
            name,num=line.split()
            r=solve(name,int(num),args.depth)
            print(json.dumps(r,separators=(',',':')),file=out,flush=True)
            if args.depth==64:
                for s,v in r['origins'].items():
                    for d in ('coupled','crossed'):
                        if v[d]['witness']:
                            print('verified',name,s,d,v[d]['witness'],flush=True)
                    for w in v['walks']:
                        if w['guard']:
                            print('guard',name,s,w['guard'],flush=True)
