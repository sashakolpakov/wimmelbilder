"""Enumerate the exact support histogram of signed norm-prime relations."""
from pathlib import Path
from math import gcd
import json
import resource
import runpy
import subprocess
import sys
import time
HERE=Path(__file__).resolve().parent
jacobi=runpy.run_path(str(HERE/"class-prime-form-panel.py"))["jacobi"]
cases=json.loads(Path(sys.argv[1]).read_text())
dest=Path(sys.argv[2]);cohort=sys.argv[3]
source=(HERE/"class-prime-form-panel.gp").read_text()+(HERE/"class-prime-form-ternary.gp").read_text()
start=time.perf_counter()
rows=[]
for case in cases:
    if case.get("cohort","structured")!=cohort:
        continue
    n=int(case['n'])
    options=[1,3,7,11,19,23,31,43,47,59,67,71,79,83,103,107,127,131,139,151,163,167,179,191,199,211,223,227,239,251]
    k=next(k for k in options if -k*n%4==1 and gcd(k,n)==1 and (k==1 or jacobi(k,n)==-1))
    cpu=resource.getrusage(resource.RUSAGE_CHILDREN)
    proc=subprocess.run(["gp","-fq","-s","160M"],input=source+f"print(ternary_case({n},{k}));\n",
                        capture_output=True,text=True,check=True)
    if proc.stderr:
        raise RuntimeError(proc.stderr)
    primes,histogram,examples=json.loads(proc.stdout)
    assert sum(histogram)<=3**18-1 and all(x%2==0 for x in histogram)
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    rows.append(dict(label=case['label'],n=str(n),k=k,primes=primes,histogram=histogram,examples=examples,
                     cpu_seconds=(after.ru_utime+after.ru_stime-cpu.ru_utime-cpu.ru_stime)))
    dest.write_text(json.dumps(dict(rows=rows,wall_seconds=time.perf_counter()-start),indent=1)+"\n")
    print(case['label'],k,sum(histogram),flush=True)
