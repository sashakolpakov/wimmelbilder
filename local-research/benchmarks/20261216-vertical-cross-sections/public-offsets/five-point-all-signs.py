"""All regular sign patterns of the width-16 section on the challenge-size controls."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
import json
from math import gcd,lcm
from pathlib import Path
import subprocess
import sys
from time import process_time
from flint import fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("lift",HERE/"five-point-n-clock.py")
lift=importlib.util.module_from_spec(spec)
spec.loader.exec_module(lift)
five=lift.five
three=five.three


def oriented(tab,sign,n):
    return [None if P is None else (P[0],sign*P[1]%n) for P in tab]


def solve(n):
    start=process_time()
    comparisons=0
    address=[]
    where="setup"
    try:
        a,b,P=five.curve(n)
        M=lcm(*range(1,1022))*(n*n-1)
        tables=[three.multiples(lift.multiply(pt,M,a,b,n),16,a,b,n) for pt in P]
        ring=fmpz_mod_poly_ctx(n)
        left=[]
        for s in (1,-1):
            where=f"left {s}"
            ls=five.groups([tables[0],oriented(tables[1],s,n)],a,b,n)[2]
            left.append((s,ls,five.product_poly(ring,ls)))
        for t in (1,-1):
            for u in (1,-1):
                where=f"right {t} {u}"
                rs=five.groups([tables[2],oriented(tables[3],t,n),oriented(tables[4],u,n)],a,b,n)[3]
                for s,ls,poly in left:
                    where=f"section {s} {t} {u}"
                    for j in range(0,len(rs),256):
                        chunk=rs[j:j+256]
                        vals=poly.multipoint_evaluate([Q[0] for _,Q in chunk])
                        product=1
                        for v in vals:
                            product=product*int(v)%n
                        comparisons+=len(ls)*len(chunk)
                        if gcd(product,n)==1:
                            continue
                        for val,(raddr,Q) in zip(vals,chunk):
                            if gcd(int(val),n)==1:
                                continue
                            for laddr,L in ls:
                                address=[*laddr,*raddr]
                                three.compare(L,Q,n)
        return dict(factor=None,comparisons=comparisons,cpu=process_time()-start)
    except three.Split as err:
        assert 1<err.factor<n and n%err.factor==0
        return dict(factor=err.factor,where=where,operation=err.operation,address=address,
                    comparisons=comparisons,cpu=process_time()-start)


def worker(row):
    family,label,n=row
    proc=subprocess.run([sys.executable,"-I",str(Path(__file__).resolve()),n],
                        capture_output=True,text=True,check=True,cwd="/tmp")
    return dict(label=label,n=n,**json.loads(proc.stdout))


def panel():
    source=HERE/"three-point-section-manifest.json"
    rows=[r for r in json.loads(source.read_text())["rows"] if r[0]=="matched"]
    assert len(rows)==28
    files=[Path(__file__),source,HERE/"three-point-section.py",HERE/"five-point-section.py",HERE/"five-point-n-clock.py"]
    freeze=dict(schedule="All eight relative-sign sectors, same points, width 16, clock lcm(1..1021)(n^2-1). Each x comparison checks two joint orientations. Full five nonzero indices only.",
                sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in files},rows=rows)
    with (HERE/"five-point-all-signs-freeze.json").open("x") as f:
        json.dump(freeze,f,indent=2)
        f.write("\n")
    with (HERE/"five-point-all-signs-rows.jsonl").open("x") as f:
        with ThreadPoolExecutor(max_workers=4) as pool:
            for r in pool.map(worker,rows):
                f.write(json.dumps(r)+"\n")
                f.flush()


if __name__=="__main__":
    if sys.argv[1:]==["panel"]:
        panel()
    else:
        print(json.dumps(solve(int(sys.argv[1]))))
