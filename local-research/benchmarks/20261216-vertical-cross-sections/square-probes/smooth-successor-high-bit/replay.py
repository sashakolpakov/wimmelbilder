"""Blind modulus-only subprocess, frozen benchmark runner, and receipt revalidation."""

from argparse import ArgumentParser
from hashlib import shake_256
import importlib.util
import json
from math import gcd, prod
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz

HERE = Path(__file__).resolve().parent
PREFIX = "smooth-successor-high-bit-v1"
DATA = HERE/"receipts.jsonl"
spec = importlib.util.spec_from_file_location("stage_benchmark",HERE.parent/"ap-torsion-benchmark.py")
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)
E = bench.odd_lcm(8192)


def stream(n,start,marked=False):
    domain = PREFIX+"/jacobi" if marked else PREFIX
    bits = n.bit_length()
    for counter in range(10**6):
        seed = f"{domain}/{n}/{start}/{counter}".encode()
        x = int.from_bytes(shake_256(seed).digest((bits+7)//8),"big") % (1<<bits)
        if x<n:
            yield x
    raise RuntimeError("origin rejection budget exhausted")


def select(n):
    for i,x in enumerate(stream(n,0,True),1):
        u = (x*x+1)%n
        g = gcd(u,n)
        if 1<g<n:
            return x,i,None,g
        if g==1 and fmpz(u).jacobi(n)==-1:
            return x,i,2*(x*x-1)*pow(u,-1,n)%n,None


def run(exe,n,x):
    output = subprocess.run([str(exe)],input=f"{n:x} {x:x} {E:x}\n",text=True,
                            capture_output=True,timeout=90,check=True)
    return output.stdout.split()


def solve(n,folder):
    records = []
    for i in range(6):
        x = next(u for u in stream(n,i) if gcd(u**3-u,n)==1)
        stage, gaussian = run(folder/"stage",n,x),run(folder/"gaussian",n,x)
        assert len(stage)==13 and len(gaussian)==9
        records.append({"x":str(x),"ap":[str(int(v,16)) for v in stage[:7]],
                        "lucas":[str(int(v,16)) for v in stage[7:11]],
                        "gaussian":[str(int(v,16)) for v in gaussian[:8]],
                        "cpu":list(map(float,[stage[11],stage[12],gaussian[8]]))})
    start = process_time()
    x,i,t,g = select(n)
    pick = {"x":str(x),"draws":i,"selection_cpu":process_time()-start}
    if g is None:
        v,g,seconds = run(folder/"marked",n,t)
        pick.update(t=str(t),V=str(int(v,16)),gcd=str(int(g,16)),cpu=float(seconds))
    else:
        pick.update(gcd=str(g),cpu=0)
    return {"n":str(n),"exponent_bits":E.bit_length(),"starts":records,"jacobi":pick}


def compile_workers(folder):
    sources = {"stage":HERE.parent/"ap-torsion-stage1.c","gaussian":HERE.parent/"ap-torsion-cayley.c",
               "marked":HERE/"jacobi-lucas.c"}
    for name,path in sources.items():
        subprocess.run(["clang","-O3","-I/opt/homebrew/opt/gmp/include","-L/opt/homebrew/opt/gmp/lib",
                        str(path),"-lgmp","-o",str(folder/name)],check=True)


def verify(rows):
    keys = [json.loads(s) for s in (HERE/"grading-keys.jsonl").read_text().splitlines()]
    assert len(keys)==len(rows)==4
    for key,row in zip(keys,rows):
        n = int(row["n"])
        primes = [int(x["r"]) for x in key["slots"]]
        assert primes[0]*primes[1]==n==int(key["n"]) and n.bit_length()==key["bits"]
        for r,entry in zip(primes,key["slots"]):
            small = entry["odd_successor_factors"]
            assert r%8==3 and len(set(small))==len(small) and 3<=min(small)<=max(small)<=8192
            assert 4*prod(small)==r+1 and E%prod(small)==0
        assert row["exponent_bits"]==E.bit_length() and len(row["starts"])==6
        stats = []
        for i,start in enumerate(row["starts"]):
            x = int(start["x"])
            assert x==next(u for u in stream(n,i) if gcd(u**3-u,n)==1)
            proper = []
            for name in ("ap","lucas","gaussian"):
                values = list(map(int,start[name]))
                assert all(g in [1,n,*primes] and n%g==0 for g in values)
                proper.append(any(1<g<n for g in values))
            # Blum 3 mod 8: odd-part killing gives the class mod 2E. The two
            # descent signs at 0 and +D distinguish its four torsion outcomes.
            for r in primes:
                D = (x**3-x)%r
                def chi(z):
                    return int(fmpz(z%r).jacobi(r))
                target = (chi(D*x),chi(D*(x-1)))
                classes = [(1,1),(chi(-1),chi(-D)),(chi(D),chi(2)),(chi(-D),chi(-2*D))]
                assert len(set(classes))==4
                assert [c==target for c in classes]==[int(g)%r==0 for g in start["ap"][3:]]
            stats.append(proper)
        pick = row["jacobi"]
        x,i,t,early = select(n)
        g = int(pick["gcd"])
        assert (x,i)==(int(pick["x"]),pick["draws"]) and g in primes
        if early is None:
            assert int(pick["t"])==t and gcd(int(pick["V"]),n)==g
            assert all((g%r==0)==(fmpz((x*x+1)%r).jacobi(r)==-1) for r in primes)
        else:
            assert early==g
        counts = [sum(s[j] for s in stats) for j in range(3)]
        seconds = [round(sum(s["cpu"][j] for s in row["starts"]),4) for j in range(3)]
        print(key["cohort"],key["bits"],"AP/Lucas/Gaussian",counts,"AP+Gaussian union",
              sum(a or c for a,_,c in stats),"CPU",seconds,"Jacobi draws/CPU",i,pick["cpu"],flush=True)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--worker",type=Path)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    if args.worker:
        print(json.dumps(solve(int(sys.stdin.readline()),args.worker)))
    elif args.verify:
        verify([json.loads(s) for s in DATA.read_text().splitlines()])
    else:
        cases = [json.loads(s) for s in (HERE/"inputs.jsonl").read_text().splitlines()]
        assert len(cases)==4
        with TemporaryDirectory() as temp, DATA.open("w") as out:
            compile_workers(Path(temp))
            for case in cases:
                ans = subprocess.run([sys.executable,__file__,"--worker",temp],input=case["n"]+"\n",
                                     text=True,capture_output=True,check=True,timeout=1800)
                row=json.loads(ans.stdout)
                out.write(json.dumps(row,separators=(",",":"))+"\n")
                out.flush()
                print("scored",case["cohort"],case["bits"],flush=True)
        verify([json.loads(s) for s in DATA.read_text().splitlines()])
