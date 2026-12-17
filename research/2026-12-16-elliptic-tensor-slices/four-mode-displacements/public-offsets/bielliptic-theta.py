"""Move both elliptic projections of one genus-two point and compare with crossed starts."""
import argparse
from hashlib import shake_256
import json
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx

here=Path(__file__).resolve().parent
base=run_path(str(here/'elliptic-hessian-four.py'))


class Guard(Exception):
    pass


def require_unit(n,z,label):
    g=gcd(n,int(z))
    if g!=1:
        raise Guard(label,str(g))


def draw(n,tag):
    count=(n.bit_length()+71)//8
    return int.from_bytes(shake_256(f'bielliptic-theta/v1/{n}/{tag}'.encode()).digest(count))%n


def models(n):
    a,x0,x1,y0,y1=(draw(n,s) for s in ('a','x0','x1','y0','y1'))
    for s,val in [('6',6),('x0',x0),('x1',x1),('y0',y0),('y1',y1)]:
        require_unit(n,val,s)
    u,v=x0*x0%n,x1*x1%n
    require_unit(n,u-v,'point difference')
    b=((y0*y0-y1*y1)*pow(u-v,-1,n)-(u*u+u*v+v*v)-a*(u+v))%n
    c=(y0*y0-u**3-a*u*u-b*u)%n
    require_unit(n,c,'c')
    require_unit(n,a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c,'discriminant')
    e2=(b,a*c%n,c*c%n)
    assert (v**3+a*v*v+b*v+c-y1*y1)%n==0
    p0=(u,y0)
    qs=[]
    for x,y in ((x0,y0),(x1,y1)):
        t,w=c*pow(x*x,-1,n)%n,c*y*pow(x**3,-1,n)%n
        assert (w*w-t**3-e2[0]*t*t-e2[1]*t-e2[2])%n==0
        qs.append((t,w))
    return (a,b,c),e2,p0,qs


def batch_units(n,vals):
    partial=[fmpz(1)]
    for x in vals:
        partial.append(partial[-1]*x%n)
    inv=pow(partial[-1],-1,n)
    out=[0]*len(vals)
    for i in range(len(vals)-1,-1,-1):
        out[i]=inv*partial[i]%n
        inv=inv*vals[i]%n
    return out


def abscissas(n,model,point,depth,reciprocal=None):
    a,b,c=map(fmpz,model)
    x,y=map(fmpz,point)
    mod=fmpz(n)
    X=(x**4-2*b*x*x-8*c*x+b*b-4*a*c)%mod
    Z=4*y*y%mod
    prevX,prevZ=x,fmpz(1)
    numerators=[];denominators=[]
    guard=None
    for i in range(2,depth+2):
        try:
            require_unit(n,X,'x numerator')
            require_unit(n,Z,'x denominator')
        except Guard as err:
            guard=[i,*err.args]
            break
        numerators.append(X)
        denominators.append(Z)
        if i==depth+1:
            break
        diff=(X-x*Z)%mod
        u=(X*x-b*Z)%mod
        v=(X+(x+a)*Z)%mod
        top=((u*u-4*c*Z*v)%mod)*prevZ%mod
        bottom=(diff*diff%mod)*prevX%mod
        prevX,prevZ,X,Z=X,Z,top,bottom
    if reciprocal is not None:
        numerators,denominators=([fmpz(reciprocal)*z%mod for z in denominators],numerators)
    values=[int(x*y%mod) for x,y in zip(numerators,batch_units(mod,denominators))]
    return values,guard


def compare(n,left,right):
    ring=fmpz_mod_poly_ctx(n)
    tables=[left,right]
    first=base['Side'](n,ring,(0,),tables)
    second=base['Side'](n,ring,(1,),tables)
    hit=base['compare'](first,second)
    if hit:
        locations=[None,None]
        for (axis,),(slot,) in zip(hit['lanes'],hit['indices']):
            locations[axis]=slot+2
        hit['multipliers']=locations
    return dict(witness=hit, global_equal_values=len(first.entries.keys() & second.entries.keys()),
                distinct_products=[len(first.entries),len(second.entries)])


def solve(name,n,depth):
    started=process_time()
    row=dict(id=name,n=str(n),depth=depth)
    try:
        e1,e2,p0,qs=models(n)
    except Guard as error:
        return dict(**row,setup_guard=error.args,cpu_s=process_time()-started)
    p,guard=abscissas(n,e1,p0,depth)
    setup=process_time()-started
    row.update(setup_guard=None,first_length=len(p),first_guard=guard,shared_cpu_s=setup)
    for label,q in zip(('coupled','crossed'),qs):
        start=process_time()
        v,g=abscissas(n,e2,q,depth,reciprocal=e1[2])
        row[label]=dict(**compare(n,p,v),second_guard=g,second_length=len(v),
                        cpu_including_shared=round(process_time()-start+setup,6))
    return dict(**row,cpu_s=round(process_time()-started,6))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('input',type=Path)
    parser.add_argument('depth',type=int)
    parser.add_argument('out',type=Path)
    parser.add_argument('--shards',type=int,default=1)
    parser.add_argument('--shard',type=int,default=0)
    args=parser.parse_args()
    with args.out.open('x') as dest:
        for i,line in enumerate(args.input.read_text().splitlines()):
            if i%args.shards==args.shard:
                name,num=line.split()
                row=solve(name,int(num),args.depth)
                print(json.dumps(row,separators=(',',':')),file=dest,flush=True)
                if args.depth==512:
                    wins=[r['witness'] for r in (row.get('coupled',{}),row.get('crossed',{})) if r.get('witness')]
                    if wins:
                        print('verified',name,wins,flush=True)
