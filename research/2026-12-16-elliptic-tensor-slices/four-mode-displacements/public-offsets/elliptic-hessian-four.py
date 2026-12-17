"""Four independent marked elliptic curves with an external tensor product section."""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
from runpy import run_path
from time import perf_counter, process_time
from flint import fmpz, fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
TWO = run_path(str(HERE / "elliptic-hessian-orbit.py"))
LAYERS = [(1, 8), (1, 32), (1, 64), (0, 8), (0, 32)]


def curve(n, lane, scalar, sites):
    mod = fmpz(n)
    x,y = (TWO["draw"](n,lane,t) for t in ("x","y"))
    b = (y*y-x**3) % n
    events = []
    for name,u in (("x",x),("y",y),("6B",6*b)):
        g = math.gcd(u,n)
        if g != 1:
            events.append([-1,name,str(g)])
    if events:
        return [], events
    (X,Z), prefixes = TWO["shared"]["ladder"](mod,fmpz(x),fmpz(0),fmpz(b),scalar,audit=True)
    events.extend([-1,f"prefix-{step}",str(g)] for step,g in prefixes if g<n)
    u,v = -1728*pow(X,3,mod)%mod, b*pow(Z,3,mod)%mod
    values = []
    for j in range(sites):
        regular = True
        for name,uv in (("U",u),("V",v)):
            g = int(uv.gcd(mod))
            if g != 1:
                regular = False
                events.append([j,"Hessian-"+name,str(g)])
        if not regular:
            break
        values.append(int(u * pow(v,-1,mod) % mod))
        u,v = pow((6912*v-u)%mod,3,mod),27*(u*u%mod)*v%mod
    return values, events


class Side:
    def __init__(self, n, ring, axes, table):
        self.n, self.ring, self.axes = n, ring, axes
        self.entries = {}
        for ix in itertools.product(*(range(len(table[i])) for i in axes)):
            value = math.prod(table[i][j] for i,j in zip(axes,ix))%n
            self.entries.setdefault(value,ix)
        self.poly = None

    def polynomial(self):
        if self.poly is None:
            level = [self.ring([-v,1]) for v in self.entries]
            while len(level)>1:
                next_level = [level[i]*level[i+1] for i in range(0,len(level)-1,2)]
                if len(level)%2:
                    next_level.append(level[-1])
                level = next_level
            self.poly = level[0]
        return self.poly


def witness(n, left, right, a, b, g):
    assert 1<g<n and n%g==0 and math.gcd(a-b,n)==g
    return dict(lanes=[left.axes,right.axes], indices=[left.entries[a],right.entries[b]],
                values=[str(a),str(b)], divisor=str(g), cofactor=str(n//g))


def compare(left, right):
    if not left.entries or not right.entries:
        return None
    if len(left.entries)>len(right.entries):
        left,right = right,left
    n = left.n
    mod = fmpz(n)
    if len(left.entries)==1:
        a = next(iter(left.entries))
        keys = list(right.entries)
        vals = [b-a if a!=b else 1 for b in keys]
    else:
        p = left.polynomial()
        keys = list(right.entries)
        # Small polynomials benefit from local remainder trees (the FLINT
        # multipoint call would otherwise build one very large tree).
        block = max(16,min(8192,2*len(left.entries)))
        vals = []
        for offset in range(0,len(keys),block):
            xs=keys[offset:offset+block]
            vals.extend(int(v) for v in p.multipoint_evaluate(xs))
        common=[i for i,x in enumerate(keys) if x in left.entries]
        if common:
            corrected = p.derivative().multipoint_evaluate([keys[i] for i in common])
            for i,z in zip(common,corrected):
                vals[i]=int(z)
    for start in range(0,len(keys),256):
        product = fmpz(1)
        for z in vals[start:start+256]:
            product=product*z%mod
        if product.gcd(mod)==1:
            continue
        for b,z in zip(keys[start:start+256], vals[start:start+256]):
            if math.gcd(z,n)==1:
                continue
            for a in left.entries:
                g = math.gcd(a-b,n)
                if 1<g<n:
                    return witness(n,left,right,a,b,g)
            raise AssertionError("nonunit evaluation after removing scalar equalities")
    return None


def brute(n,A,B):
    return any(1<math.gcd(a-b,n)<n for a in A for b in B)


def selftest():
    rng=random.Random(901019)
    total=0
    for n in (35,77,221,383*397,7*11*13):
        for j in range(100):
            a=[rng.randrange(n) for _ in range(rng.randrange(0,20))]
            b=[rng.randrange(n) for _ in range(rng.randrange(0,27))]
            if j%3 and a:
                b.extend([a[0],a[0]])
            if j%5==0 and len(a)>1:
                b.extend(a)
            r=fmpz_mod_poly_ctx(n)
            A,B=Side(n,r,(0,),[a,b]),Side(n,r,(1,),[a,b])
            assert bool(compare(A,B))==brute(n,a,b)
            total+=1
    return total


def layer(n, tables, guards):
    ring=fmpz_mod_poly_ctx(n)
    sides={}
    def side(axes):
        if axes not in sides:
            sides[axes]=Side(n,ring,axes,tables)
        return sides[axes]
    checks={}
    for mask in range(1,16):
        left=tuple(i for i in range(2) if mask>>i&1)
        right=tuple(i for i in range(2,4) if mask>>i&1)
        checks[str(mask)] = compare(side(left),side(right))
    added={}
    for i,j in ((0,1),(2,3)):
        added[f"{i}={j}"]=compare(side((i,)),side((j,)))
    self_hits=[]
    for i,values in enumerate(tables):
        found=None
        for j,a in enumerate(values):
            if j+1>=len(values):
                break
            # Empty and identical values cannot give a proper factor.
            product=fmpz(1)
            for b in values[j+1:]:
                if a!=b: product=product*(a-b)%n
            if int(product.gcd(n))==1:continue
            for k in range(j+1,len(values)):
                g=math.gcd(a-values[k],n)
                if 1<g<n:
                    found=dict(lane=i,ix=[j,k],values=[str(a),str(values[k])],divisor=str(g),cofactor=str(n//g))
                    break
            if found:break
        self_hits.append(found)
    return dict(lengths=list(map(len,tables)),guards=guards,masks=checks,other_pairs=added,self_returns=self_hits)


def solve(row):
    n=int(row["n"]);layers={};preps={}
    for name,m,w in (("raw",1,64),("N2-1",n*n-1,32)):
        c=process_time();h=perf_counter()
        data=[curve(n,i,m,w) for i in range(4)]
        preps[name]=dict(cpu=process_time()-c,wall=perf_counter()-h)
        for width in ((8,32,64) if name=="raw" else (8,32)):
            c=process_time();h=perf_counter()
            ans=layer(n,[v[:width] for v,g in data],[[e for e in g if e[0]<width] for v,g in data])
            ans["cpu"]=process_time()-c;ans["wall"]=perf_counter()-h
            layers[f"{name}/{width}"]=ans
    return dict(**row,preparation=preps,layers=layers)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group",choices=["hard","known","other"])
    parser.add_argument("--integer",type=int)
    parser.add_argument("--selftest",action="store_true")
    args=parser.parse_args()
    if args.selftest:
        print("exhaustive function tests",selftest());return
    if args.integer:
        print(json.dumps(solve(dict(cohort="custom",id="custom",n=str(args.integer)))));return
    with (HERE/"elliptic-hessian-four-inputs.tsv").open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    classify=lambda r:{"hard":"hard","historical RSA":"known"}.get(r["cohort"],"other")
    rows=[r for r in rows if args.group is None or classify(r)==args.group]
    path=HERE/f"elliptic-hessian-four-{args.group or 'all'}.jsonl"
    digest=hashlib.sha256((HERE/"elliptic-hessian-four-protocol.md").read_bytes()).hexdigest()
    with path.open("w") as f:
        for row in rows:
            out=solve(row);out["protocol_sha256"]=digest
            print(json.dumps(out,separators=(",",":")),file=f,flush=True)
            if row["cohort"]=="hard" and any(
                any(q["masks"].values()) or any(q["other_pairs"].values()) or any(q["self_returns"]) or
                any(1<int(e[2])<int(row["n"]) for slot in q["guards"] for e in slot) for q in out["layers"].values()):
                print("HARD SPLIT",row["id"],path,flush=True)
    print("finished",len(rows),path.name,flush=True)


if __name__=="__main__":
    main()
