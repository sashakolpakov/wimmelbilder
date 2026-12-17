"""Frozen modulus-only test of the Jacobi-prescribed horizontal bielliptic row."""
import argparse
from collections import Counter
from hashlib import shake_256,sha256
from math import gcd
from pathlib import Path
import json
import time

from flint import fmpz


HERE=Path(__file__).resolve().parent


def uniform(n,tag):
    width=n.bit_length()
    for retry in range(10000):
        key=f"bielliptic-prescribed-row/v1/{n}/{tag}/{retry}".encode()
        x=int.from_bytes(shake_256(key).digest((width+7)//8),"big") % (1<<width)
        if x<n:
            return x


def inputs(group):
    if group=='known':
        p=HERE.parents[1]/'cubic-reproducibility-audit/known-rsa/N.tsv'
    else:
        p=HERE/{'hard':'user-rsa-28-decimals.tsv','matched':'elliptic-large-balanced.tsv','holdout':'elliptic-higher-arity-holdout.tsv'}[group]
    return [(name,int(n)) for name,n in (s.split()[:2] for s in p.read_text().splitlines())],sha256(p.read_bytes()).hexdigest()


def curve_f(x,coeff,n):
    a,b,c=coeff
    return (((x+a)*x+b)*x+c)%n


def setup(n):
    mod=fmpz(n)
    for d in range(2,n):
        symbol=int(fmpz(d).jacobi(mod))
        if symbol==-1:
            break
        if not symbol:
            v=gcd(d,n)
            if 1<v<n:
                return {"factor":str(v),"pilot_trials":d-1,"label":"Jacobi"}
    for j in range(10000):
        x=uniform(n,f"x0/{j}")
        k=uniform(n,f"k/{j}")
        h=x*x%n
        a=(k*k-2*h-d)%n
        b=(h*h+2*h*d)%n
        c=-h*h*d%n
        disc=(a*a*b*b-4*b*b*b-4*a*a*a*c-27*c*c+18*a*b*c)%n
        e1=(a,b,c); e2=(b,a*c%n,c*c%n); vv=-h*h%n
        deriv=(3*vv*vv+2*b*vv+a*c)%n
        guards=(('6',6),('x0',x),('k',k),('D-h',d-h),('D-k²',d-k*k),('disc',disc),('Fprime',deriv))
        for tag,val in guards:
            v=gcd(val,n)
            if 1<v<n:
                return {"factor":str(v),"pilot_trials":d-1,"label":tag,"pair_trials":j+1}
            if v==n:
                break
        else:
            w0=(c*k*pow(fmpz(x),-1,mod))%n
            t0=-h*d%n
            assert (curve_f(h,e1,n)-(k*h)**2)%n==0
            tangent_k=((3*h*h+2*a*h+b)*pow(fmpz(2*k*h%n),-1,mod))%n
            assert tangent_k==k
            double_x=(tangent_k*tangent_k-a-2*h)%n
            assert double_x==d%n and (tangent_k*(h-d)-k*h)%n==(-k*d)%n
            assert (c*pow(fmpz(d),-1,mod))%n==vv
            assert curve_f(vv,e2,n)==k*k*pow(h,4,n)*d%n
            assert ((b-3*vv)*(b+vv)-4*a*c-4*k*k*h*h*d)%n==0
            assert (deriv-h*h*((h-d)**2-k*k*d))%n==0
            assert (curve_f(t0,e2,n)-w0*w0)%n==0
            return {"D":d,"h":str(h),"k":str(k),"x0":str(x),"pair_trials":j+1,
                    "pilot_trials":d-1,"e2":list(map(str,e2)),"starts":[[str(t0),str(w0)],["0",str(c)]]}
    raise RuntimeError("unexpected all-bad setup")


def elliptic_lane(n,cfg,start,cap):
    m=fmpz(n)
    a,b,c=map(fmpz,cfg['e2'])
    q=tuple(map(fmpz,start)); cur=q
    h,k,d=fmpz(cfg['h']),fmpz(cfg['k']),cfg['D']; v=(-h*h)%m
    count=Counter()
    hits=[]; first_event=None
    for j in range(2,cap+2):
        if cur is None:
            cur=q
        else:
            x,y=cur
            if q[0]==x:
                if q[1]==(-y)%m:
                    cur=None;count['global_infinity']+=1;continue
                if q[1]!=y:
                    g=gcd(int(y-q[1]),n);assert 1<g<n
                    event={"index":j,"source":"mixed_sign_guard","factor":str(g)}
                    first_event=first_event or event;hits.append(event);break
                num=(3*x*x+2*a*x+b)%m; den=(2*y)%m
            else:
                num=(q[1]-y)%m; den=(q[0]-x)%m
            g=gcd(int(den),n)
            if g!=1:
                assert 1<g<n
                event={"index":j,"source":"addition_guard","factor":str(g)}
                first_event=first_event or event;hits.append(event);break
            slope=num*pow(den,-1,m)%m
            u=(slope*slope-a-x-q[0])%m
            cur=(u,(slope*(x-u)-y)%m)
        x,y=cur
        residual=((x+h*d)**2-k*k*h*h*d)%m
        diagonal=(x-v)%m
        ordinate=(y*y-k*k*h**4*d)%m
        assert ordinate==diagonal*residual%m
        assert (y*y-h*h*(x+h*d)**2-x*residual)%m==0
        native=gcd(int(residual),n)
        assert native!=n  # Jacobi(D,N)=-1, both scales units
        if native>1:
            assert n%native==0 and y*y%native==k*k*h**4*d%native
            event={"index":j,"source":"residual","factor":str(native),"T":str(x),"W":str(y)}
            hits.append(event);first_event=first_event or event
        for tag,xval in [('diagonal',diagonal),('ordinate',ordinate)]:
            g=gcd(int(xval),n)
            if 1<g<n:
                count[tag+'_proper']+=1
                if tag=='diagonal':
                    event={"index":j,"source":tag,"factor":str(g)}
                    hits.append(event);first_event=first_event or event
            elif g==n:
                count[tag+'_global']+=1
        count['searched']+=1
    return {"counts":dict(count),"hits":hits,"first":first_event}


def scalar_lane(n,d,idx,cap):
    hits=[]
    for j in range(2,cap+2):
        u=uniform(n,f"scalar/{idx}/{j}")
        g=gcd(u*u-d,n)
        if g>1:
            assert g<n and n%g==0
            hits.append({"index":j,"source":"scalar","factor":str(g),"u":str(u)})
    return {"counts":{"searched":cap},"hits":hits,"first":next(iter(hits),None)}


def run(n,cap):
    ticks=time.process_time(); cfg=setup(n)
    out=dict(n=str(n),setup=cfg,cap=cap,setup_cpu=time.process_time()-ticks)
    if 'factor' in cfg:
        return out
    for i,key in enumerate(('natural','B','scalar_0','scalar_1')):
        start=time.process_time()
        row=elliptic_lane(n,cfg,cfg['starts'][i],cap) if i<2 else scalar_lane(n,cfg['D'],i-2,cap)
        row['cpu']=time.process_time()-start;out[key]=row
    out['first']=next((k for k in ('natural','B','scalar_0','scalar_1') if out[k]['first']),None)
    return out


def main():
    p=argparse.ArgumentParser()
    p.add_argument("panel",choices=("holdout","known","matched","hard"))
    opt=p.parse_args(); group=opt.panel; rows,key=inputs(group)
    protocol=sha256((HERE/'bielliptic-prescribed-row-protocol.md').read_bytes()).hexdigest()
    cap=2048 if group=='holdout' else 512
    with (HERE/f'bielliptic-prescribed-row-{group}.jsonl').open('w') as f:
        for label,n in rows:
            row=run(n,cap)
            row.update(name=label,panel=group,input_sha256=key,protocol_sha256=protocol)
            print(json.dumps(row,separators=(',',':')),file=f,flush=True)


if __name__=='__main__':
    main()

