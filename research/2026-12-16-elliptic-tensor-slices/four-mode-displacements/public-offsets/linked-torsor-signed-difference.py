"""Batched torsor/twist difference-order and crossed-direction section, from N."""
import json
import math
import sys
from pathlib import Path
from runpy import run_path
from time import monotonic,process_time

from flint import fmpz, fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
LINK=run_path(str(HERE/"torsor-linked-twist-self-bsgs.py"))
GROUP=run_path(str(HERE/"bielliptic-prescribed-bsgs.py"))
WIDTH=128
CLOCK=math.lcm(*range(1,256,2)) << 16
SEED="torsor-mixed-difference-decod17-v1"


def x_tables(n,A,C,P,rescale,guards):
    mod=fmpz(n)
    co=tuple(map(fmpz,(A,C,0)))
    q=GROUP["scale"](tuple(map(fmpz,P)),CLOCK,co,mod)
    def multiples(step,count,tag):
        result=[]
        point=None
        for index in range(1,count+1):
            point=GROUP["add"](point,step,co,mod)
            if point is None:
                guards.append([tag,index,str(n)])
                result.append(None)
                continue
            x,y=map(int,point)
            assert (y*y-x*(x*x+A*x+C))%n==0
            for z in (x,y):
                g=math.gcd(z,n)
                if g!=1:
                    guards.append([tag,index,str(g)])
            result.append(x*rescale%n)
        return result
    return (multiples(q,2*WIDTH-1,"baby"),
            multiples(GROUP["scale"](q,2*WIDTH,co,mod),WIDTH,"giant"))


def aggregate(n,items):
    prod=1
    for v in items:
        prod=prod*int(v)%n
    return str(prod),str(math.gcd(n,prod))


def comparand(n,ctx,left,right):
    count=len(left)*len(right)
    if not count:
        return dict(cells=0)
    prod=GROUP["product"]([ctx([-x,1]) for x in left])
    values=prod.multipoint_evaluate(right)
    res,g=aggregate(n,values)
    factors=set()
    if int(g)!=1:
        for z,value in zip(right,values):
            if math.gcd(int(value),n)>1:
                factors.update(math.gcd(n,z-x) for x in left)
    return dict(cells=count,product=res,gcd=g,
                proper=[str(p) for p in sorted(factors) if 1<p<n])


def quadratics(n,ctx,A,C,L,R,guards,tag):
    out=[]
    for i,(x,z) in enumerate(zip(L,R),1):
        if x is None or z is None:
            continue
        den=(x-z)**2%n
        g=math.gcd(n,den)
        if g!=1:
            guards.append([tag,i,str(g)])
            continue
        inv=pow(den,-1,n)
        trace=2*((x+z)*(x*z+C)+2*A*x*z)*inv%n
        norm=(x*z-C)**2*inv%n
        out.append((i,ctx([norm,-trace,1])))
    return out


def remainder_tree(poly,polys):
    levels=[polys]
    while len(levels[-1])>1:
        a=levels[-1]
        levels.append([a[i]*a[i+1] for i in range(0,len(a)-1,2)]+(a[-1:] if len(a)%2 else []))
    rem=[poly%levels[-1][0]]
    for branches in reversed(levels[:-1]):
        rem=[rem[i//2]%v for i,v in enumerate(branches)]
    return rem


def linear_norm(n,g,r):
    v,u=int(r[0]),int(r[1])
    return (v*v-int(g[1])*v*u+int(g[0])*u*u)%n


def mixed(n,left,right):
    if not left or not right:
        return dict(cells=0)
    product=GROUP["product"]([f for _,f in left])
    gs=[g for _,g in right]
    remainders=remainder_tree(product,gs)
    values=[linear_norm(n,g,r) for g,r in zip(gs,remainders)]
    ans,divisor=aggregate(n,values)
    hits=[]
    full=[]
    if int(divisor)!=1:
        for (k,g),v in zip(right,values):
            if math.gcd(n,v)==1:
                continue
            for i,f in left:
                rem=f%g
                scalar=linear_norm(n,g,rem)
                d=math.gcd(n,scalar)
                if d==n:
                    full.append([i,k])
                    content=math.gcd(n,int(rem[0]),int(rem[1]))
                    if 1<content<n:
                        hits.append([i,k,str(content)])
                elif 1<d<n:
                    hits.append([i,k,str(d)])
    return dict(cells=len(left)*len(right),product=ans,gcd=divisor,proper=hits,
                simultaneous_resultant_zeros=full)


def solve(n,label):
    wall,cpu=monotonic(),process_time()
    row=dict(n=str(n),index=label,seed=SEED+"-"+str(label),width=WIDTH,guards=[],proper_divisors=[])
    setup,model=LINK["origins"](n,row["seed"])
    row["guards"].extend(["origin",None,str(g)] for g in setup if g!=1)
    factors={int(g) for _,_,g in row["guards"]}
    if model is not None:
        A,C,P,lam,Q,_=model
        ctx=fmpz_mod_poly_ctx(n)
        inv=pow(lam,-1,n)
        try:
            lb,lg=x_tables(n,A,C,P,1,row["guards"])
            rb,rg=x_tables(n,lam*A%n,lam*lam*C%n,Q,inv,row["guards"])
        except GROUP["Guard"] as exc:
            g=math.gcd(int(exc.args[0]),n)
            assert g>1
            row["guards"].append(["elliptic_denominator",None,str(g)])
        else:
            live=lambda v:[x for x in v if x is not None]
            row["shared_setup_seconds"]=monotonic()-wall
            t=monotonic()
            row["old"]=comparand(n,ctx,live(lb[::2]),live(rb[::2]))
            row["left_self"]=comparand(n,ctx,live(lb[:WIDTH]),live(lg))
            row["right_self"]=comparand(n,ctx,live(rb[:WIDTH]),live(rg))
            row["three_comparator_seconds"]=monotonic()-t
            t=monotonic()
            left=quadratics(n,ctx,A,C,lb[:WIDTH],rb[:WIDTH],row["guards"],"baby_pair")
            right=quadratics(n,ctx,A,C,lg,rg,row["guards"],"giant_pair")
            row["mixed"]=mixed(n,left,right)
            row["mixed_seconds"]=monotonic()-t
            for tag in ("old","left_self","right_self"):
                factors.update(map(int,row[tag].get("proper",[])))
            factors.update(int(h[2]) for h in row["mixed"].get("proper",[]))
    factors.update(int(g) for _,_,g in row["guards"])
    row["proper_divisors"]=[str(g) for g in sorted(factors) if 1<g<n]
    assert all(n%int(g)==0 for g in row["proper_divisors"])
    row.update(wall_seconds=monotonic()-wall,cpu_seconds=process_time()-cpu)
    return row


if __name__=="__main__":
    for label,line in enumerate(sys.stdin):
        print(json.dumps(solve(int(line),label),separators=(",",":")),flush=True)
