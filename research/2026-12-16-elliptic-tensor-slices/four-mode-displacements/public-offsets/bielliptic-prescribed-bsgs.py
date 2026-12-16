"""Modulus-only BSGS for one marked quadratic point, and matched scalar root search."""
import argparse
import itertools
import json
import math
from pathlib import Path
from runpy import run_path
from time import process_time
from hashlib import sha256
from flint import fmpz, fmpz_mod_poly_ctx


HERE=Path(__file__).resolve().parent
BASE=run_path(str(HERE/'bielliptic-prescribed-row.py'))
M=512


class Guard(Exception):
    pass


def add(P,Q,co,n):
    if P is None: return Q
    if Q is None: return P
    a,b,_=co; x,y=P; u,v=Q
    if x==u:
        if (y+v)%n==0: return None
        if y!=v:
            raise Guard(int(math.gcd(int(y-v),int(n))))
        num=(3*x*x+2*a*x+b)%n
        den=2*y%n
    else:
        num=(v-y)%n; den=(u-x)%n
    try: inverse=pow(den,-1,n)
    except (ValueError,ZeroDivisionError):
        raise Guard(int(math.gcd(int(den),int(n)))) from None
    slope=num*inverse%n
    X=(slope*slope-a-x-u)%n
    return X,(slope*(x-X)-y)%n


def scale(P,k,co,n):
    Q=None
    for bit in bin(k)[2:]:
        Q=add(Q,Q,co,n)
        if bit=='1':
            Q=add(Q,P,co,n)
    return Q


def product(polys):
    while len(polys)>1:
        polys=[polys[i]*polys[i+1] for i in range(0,len(polys)-1,2)]+(polys[-1:] if len(polys)%2 else [])
    return polys[0]


def proper(x,n):
    g=math.gcd(int(x),int(n))
    return int(g) if 1<g<n else None


def section_point(p,P,j,co,t,l,d):
    r=fmpz(p)
    T=scale(tuple(x%r for x in P),j,[x%r for x in co],r)
    return T is not None and ((T[0]-t)**2-d*l*l)%r==0


def trajectory(n,cfg,P,m):
    tic=process_time()
    ctx=fmpz_mod_poly_ctx(n); mod=fmpz(n); d=cfg['D'];h,k=fmpz(cfg['h']),fmpz(cfg['k'])
    co=tuple(map(fmpz,cfg['e2']));P=tuple(map(fmpz,P))
    t=-h*d%mod; l=k*h%mod; w=l*h%mod
    rows=[]; hits=[]; babies=[]; stage="baby"; step=1
    try:
        cur=P
        for step in range(1,m+1):
            if cur is not None:
                babies.append((step,cur[0]))
            if step<m:
                cur=add(cur,P,co,mod)
        giant=cur; stage="giant_step"; jump=add(cur,cur,co,mod)
        for i in range(m):
            step=(2*i+1)*m; stage="giant"
            if giant is None:
                poly=ctx([t*t-d*l*l,-2*t,1])
            else:
                L,Y=giant
                delta=(t-L)%mod; center=(delta*delta-d*l*l)%mod
                g=proper(center,n)
                if g:
                    assert section_point(g,P,step,co,t,l,d)
                    hits.append((step,g))
                    if i+1<m: giant=add(giant,jump,co,mod)
                    continue
                assert center!=0
                den0=(delta*delta+d*l*l)%mod
                den1=(2*delta*l)%mod
                B=(co[0]+t+L)%mod
                f0=(Y*Y+d*w*w-B*den0-d*l*den1)%mod
                # Both giant signs are needed at a positive center to search ±Z and ±bar Z.
                # A baby abscissa handles the two baby signs only.
                polys=[]
                for sy in (Y,-Y):
                    f1=(2*sy*w-B*den1-l*den0)%mod
                    polys.append(ctx([(f0*f0-d*f1*f1)%mod,(-2*f0*den0+2*d*f1*den1)%mod,center*center%mod]))
                poly=polys[0]*polys[1]
            rows.append((step,poly))
            if i+1<m: giant=add(giant,jump,co,mod)
    except Guard as failure:
        g=failure.args[0]
        assert 1<g<n and n%g==0
        return dict(guard=dict(stage=stage,index=step,divisor=str(g)),hits=sorted(set(hits)),
                    babies=len(babies),giants=len(rows),cpu=process_time()-tic)
    if rows and babies:
        table=product([p for _,p in rows])
        values=table.multipoint_evaluate([x for _,x in babies])
        for (b,x),v in zip(babies,values):
            if math.gcd(int(v),n)==1:
                continue
            for j,poly in rows:
                g=proper(poly(x),n)
                if not g: continue
                # The quadratic conjugate is either of the two conjugate target points.
                # x equality supplies either sign on the rational giant-baby sum.
                valid=[u for u in (j-b,j+b) if u>0 and section_point(g,P,u,co,t,l,d)]
                assert valid,(j,b,g)
                hits.extend((u,g) for u in valid)
    return dict(guard=None,babies=len(babies),giants=len(rows),hits=sorted(set(hits)),cpu=process_time()-tic)


def scalar_table(n,d,m):
    ctx=fmpz_mod_poly_ctx(n)
    return product([ctx([b*b-d,2*b,1]) for b in range(1,2*m+1)])


def scalar_interval(n,d,m,table,lane):
    tic=process_time(); start=BASE['uniform'](n,f'bsgs/scalar/{lane}')
    xs=[(start+2*m*i)%n for i in range(m)]
    vals=table.multipoint_evaluate(xs)
    h=[]; g=proper(start*start-d,n)
    if g:h.append((0,g))
    for i,(x,v) in enumerate(zip(xs,vals)):
        if math.gcd(int(v),n)==1:continue
        for j in range(1,2*m+1):
            g=proper((x+j)**2-d,n)
            if g:
                assert n%g==0 and (start+2*m*i+j)**2%g==d%g
                h.append((2*m*i+j,g))
    return dict(start=str(start),hits=h,cpu=process_time()-tic)


def scalar(n,d,m):
    tic=process_time()
    table=scalar_table(n,d,m)
    prep=process_time()-tic
    out=[scalar_interval(n,d,m,table,lane) for lane in range(2)]
    return prep,out


def main():
    ap=argparse.ArgumentParser();ap.add_argument("group",choices=("holdout","known","hard","matched"));ns=ap.parse_args()
    rows,ih=BASE['inputs'](ns.group)
    ph=sha256((HERE/'bielliptic-prescribed-bsgs-protocol.md').read_bytes()).hexdigest()
    with (HERE/f'bielliptic-prescribed-bsgs-{ns.group}.jsonl').open('w') as f:
        for name,n in rows:
            tic=process_time(); cfg=BASE['setup'](n)
            setup_cpu=process_time()-tic
            assert 'factor' not in cfg
            a,b=(trajectory(n,cfg,P,M) for P in cfg['starts'])
            prep,ss=scalar(n,cfg['D'],M)
            row=dict(name=name,n=str(n),M=M,cap=2*M*M,setup_cpu=setup_cpu,natural=a,B=b,scalar_prep_cpu=prep,
                     scalars=ss,protocol_sha=ph,input_sha=ih,total_cpu=process_time()-tic)
            print(json.dumps(row,separators=(',',':')),file=f,flush=True)


if __name__=='__main__':
    main()

