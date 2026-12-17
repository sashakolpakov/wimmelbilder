"""Modulus-only lower bounds for the orders left by the largest five-point clock."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
import json
from math import lcm
from pathlib import Path
import subprocess
import sys
from time import process_time
from flint import fmpz, fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("lift",HERE/"five-point-n-clock.py")
lift=importlib.util.module_from_spec(spec)
spec.loader.exec_module(lift)
five=lift.five
three=five.three
WIDTH=8192


class Common(Exception):
    pass


def table(P,n,a,b):
    # At length k, add [k]P to [1]P,...,[k]P to double the range.
    if P is None:
        raise Common("identity origin")
    pts=[tuple(map(fmpz,P))]
    while len(pts)<WIDTH:
        x,y=pts[-1]
        prefix=[]
        prod=fmpz(1)
        for X,Y in pts[:-1]:
            den=(X-x)%n
            prefix.append((prod,den,Y-y,X))
            prod=prod*den%n
        den=2*y%n
        prefix.append((prod,den,3*x*x+2*a*x+b,x))
        prod=prod*den%n
        if prod.gcd(n)!=1:
            for _,den,_,_ in prefix:
                if 1<den.gcd(n)<n:
                    raise three.Split(int(den.gcd(n)),"multiple-table denominator")
            raise Common("shared abscissa or identity in multiple table")
        inv=pow(prod,-1,n)
        added=[]
        for prior,den,num,X in reversed(prefix):
            slope=num*inv*prior%n
            z=(slope*slope-a-x-X)%n
            added.append((z,(slope*(x-z)-y)%n))
            inv=inv*den%n
        pts.extend(reversed(added))
    return pts


def solve(decimal):
    start=process_time()
    n=fmpz(decimal)
    result={}
    try:
        made=five.curve(decimal)
        if made is None:
            raise Common("singular")
        a,b,pts=made
        M=lcm(*range(1,1022))*(decimal**2-1)
        P=lift.multiply(pts[0],M,a,b,decimal)
        babies=table(P,n,fmpz(a),fmpz(b))
        giants=table(babies[-1],n,fmpz(a),fmpz(b))
        ring=fmpz_mod_poly_ctx(n)
        # The baby [WIDTH]P already occurs as giant 1, so exclude it.
        baby_x=[x for x,_ in babies[:-1]]
        polys=[ring([-x,1]) for x in baby_x]
        while len(polys)>1:
            it=iter(polys)
            polys=[v*next(it,ring([1])) for v in it]
        vals=polys[0].multipoint_evaluate([x for x,_ in giants])
        prod=fmpz(1)
        for v in vals:
            prod=prod*int(v)%n
        if prod.gcd(n)!=1:
            for j,val in enumerate(vals,1):
                if fmpz(int(val)).gcd(n)==1:
                    continue
                X,Y=giants[j-1]
                for i,(x,y) in enumerate(babies[:-1],1):
                    three.check(int(X-x),decimal,f"giant/baby {j},{i}")
                    if x==X:
                        three.check(int(Y-y),decimal,f"giant/baby signs {j},{i}")
            raise Common("global collision")
        result=dict(status="cleared",factor=None,order_strictly_above=WIDTH**2,
                    resultant_residue=str(prod))
    except three.Split as e:
        assert 1<e.factor<decimal and decimal%e.factor==0
        result=dict(status="split",factor=e.factor,where=e.operation)
    except Common as e:
        result=dict(status="unresolved global event",factor=None,where=str(e))
    result["cpu"]=process_time()-start
    return result


def child(row):
    family,label,n=row
    data=json.loads(subprocess.run([sys.executable,"-I",str(Path(__file__).resolve()),n],
                    capture_output=True,text=True,check=True,cwd="/tmp").stdout)
    return dict(family=family,label=label,n=n,**data)


def panel():
    inp=HERE/"three-point-section-manifest.json"
    fs=[inp,Path(__file__),HERE/"five-point-n-clock.py",HERE/"five-point-section.py",HERE/"three-point-section.py"]
    setting=dict(width=WIDTH,curve_seed="same five points",origin="first point",
                 clock="lcm(1,...,1021) times (n^2-1)",hashes={p.name:sha256(p.read_bytes()).hexdigest() for p in fs})
    with (HERE/"five-point-order-clearance-freeze.json").open("x") as out:
        json.dump(setting,out,indent=2)
        out.write("\n")
    rows=[r for r in json.loads(inp.read_text())["rows"] if r[0] in ("hard","solved","matched")]
    with (HERE/"five-point-order-clearance-rows.jsonl").open("x") as out:
        with ThreadPoolExecutor(max_workers=3) as pool:
            for r in pool.map(child,rows):
                out.write(json.dumps(r)+"\n")
                out.flush()


if __name__=="__main__":
    if sys.argv[1:]==["panel"]:
        panel()
    else:
        print(json.dumps(solve(int(sys.argv[1]))))
