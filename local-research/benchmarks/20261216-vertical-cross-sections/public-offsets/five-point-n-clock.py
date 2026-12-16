"""Compare one public n-dependent clock on the frozen five-point sections."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
import json
from math import lcm
from pathlib import Path
import subprocess
import sys
from flint import fmpz

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("five",HERE/"five-point-section.py")
five=importlib.util.module_from_spec(spec)
spec.loader.exec_module(five)


def multiply(P,k,a,b,n):
    modulus=fmpz(n)
    point=(fmpz(P[0]),fmpz(P[1]))
    a,b=fmpz(a),fmpz(b)
    def add(U,V):
        if U is None or V is None:
            return V if U is None else U
        x,y=U
        v,w=V
        if x==v:
            if y!=w:
                five.three.check(int(y-w),n,"equal/opposite orientations")
                assert (y+w)%modulus==0
                return None
            if y==0:
                return None
            den,num=2*y,3*x*x+2*a*x+b
        else:
            den,num=v-x,w-y
        div=den.gcd(modulus)
        if div!=1:
            assert 1<div<modulus
            raise five.three.Split(int(div),"slope denominator")
        slope=num*pow(den,-1,modulus)%modulus
        xx=(slope*slope-a-x-v)%modulus
        return xx,(slope*(x-xx)-y)%modulus
    U=None
    for bit in bin(k)[2:]:
        U=add(U,U)
        if bit=="1":
            U=add(U,point)
    return tuple(map(int,U)) if U is not None else None


def test():
    for p in (101,179,1009,10007):
        curve=five.curve(p)
        if curve is None:
            continue
        a,b,pts=curve
        for P in pts:
            for k in (1,2,15,69,137,65535,987654321):
                assert multiply(P,k,a,b,p)==five.three.mul(P,k,a,b,p)


def run(n):
    five.three.CLOCK=lcm(*range(1,1022))*(n*n-1)
    five.three.mul=multiply
    return five.search(n)


def child(row):
    family,label,n=row
    result=json.loads(subprocess.run([sys.executable,"-I",str(Path(__file__).resolve()),n],
                      cwd="/tmp",capture_output=True,text=True,check=True).stdout)
    assert result["factor"] is None or (1<result["factor"]<int(n) and int(n)%result["factor"]==0)
    return dict(family=family,label=label,n=n,**result)


def panel():
    test()
    inp=HERE/"three-point-section-manifest.json"
    files=[inp,HERE/"five-point-section.py",HERE/"three-point-section.py",Path(__file__)]
    frozen=dict(clock="lcm(1..1021) times (n^2-1)",width=16,all_rows=120,
                prediction="Can only reduce both projected group orders relative to B=1021; extra one-prime hits require unequal local annihilation. Keep all earlier panels.",
                hashes={p.name:sha256(p.read_bytes()).hexdigest() for p in files})
    with (HERE/"five-point-n-clock-freeze.json").open("x") as f:
        json.dump(frozen,f,indent=2)
        f.write("\n")
    with (HERE/"five-point-n-clock-rows.jsonl").open("x") as out:
        with ThreadPoolExecutor(max_workers=3) as pool:
            for r in pool.map(child,json.loads(inp.read_text())["rows"]):
                out.write(json.dumps(r)+"\n")
                out.flush()


if __name__=="__main__":
    if sys.argv[1:]==["panel"]:
        panel()
    else:
        print(json.dumps(run(int(sys.argv[1]))))
