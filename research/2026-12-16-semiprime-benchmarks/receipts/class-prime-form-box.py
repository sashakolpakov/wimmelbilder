"""Exact meet-in-the-middle test for three written norm-prime classes."""
from pathlib import Path
import json
from math import gcd
import resource
import runpy
import subprocess
import sys
import time
HERE=Path(__file__).resolve().parent
jacobi=runpy.run_path(str(HERE/"class-prime-form-panel.py"))["jacobi"]
inputs=json.loads(Path(sys.argv[1]).read_text())
out=Path(sys.argv[2])
cohort=sys.argv[3]
source=(HERE/"class-prime-form-panel.gp").read_text()+(HERE/"class-prime-form-box.gp").read_text()
sieve=bytearray([1])*10001
sieve[:2]=b"\x00\x00"
for a in range(2,101):
    if sieve[a]:
        sieve[a*a::a]=b"\x00"*len(sieve[a*a::a])
start=time.perf_counter()
rows=[]
for row in inputs:
    if row.get("cohort","structured")!=cohort:
        continue
    n=int(row["n"])
    k=next(k for k in [1]+[i for i in range(7,len(sieve)) if sieve[i]]
           if gcd(n,k)==1 and (k==1 or jacobi(k,n)==-1) and (-k*n)%8==1
           and (-k*n)%3==1 and (-k*n)%5 in (1,4))
    before=resource.getrusage(resource.RUSAGE_CHILDREN)
    p=subprocess.run(["gp","-fq"],input=source+f"print(box_case({n},{k}));\n",
                     capture_output=True,text=True,check=True)
    if p.stderr:
        raise RuntimeError(p.stderr)
    matches,entries,checked,forms=json.loads(p.stdout)
    factors=set()
    roots={}
    for vector,u,kind,value in checked:
        if kind==1:
            assert 1<value<n and n%value==0
            factors.add(value)
        elif kind==2:
            assert value*value%n==u%n
            for v in roots.get(u,[]):
                for g in (gcd(n,value+v),gcd(n,value-v)):
                    if 1<g<n:
                        factors.add(g)
            roots.setdefault(u,[]).append(value)
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    rows.append(dict(label=row['label'],n=str(n),k=k,matches=matches,distinct_table_entries=entries,
          checked=checked,factors=sorted(map(str,factors)),residuals=forms,
          cpu_seconds=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime))
    out.write_text(json.dumps(dict(wall_seconds=time.perf_counter()-start,rows=rows),indent=1)+"\n")
    print(row['label'],k,matches,len(factors),flush=True)
