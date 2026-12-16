"""Reuse one unmodified genus-two coefficient matrix for 256 native row and column changes."""
from pathlib import Path
from time import process_time_ns
from hashlib import sha256
from math import gcd
from runpy import run_path
import json

here=Path(__file__).resolve().parent
policy=run_path(str(here/'tensor-adaptive-prime-section.py')); engine=policy['ENGINE']; compress=policy['compressed']
identifiers={'holdout-02','holdout-03','holdout-06','holdout-11'}
panel=(here/'tensor-adaptive-holdout.tsv').read_bytes()
assert sha256(panel).hexdigest()=='fb55919d654d91041ec0a9c568668b0e48cc7ce5a259b009115b7a9a716b6d1b'
protocol=sha256((here/'tensor-fixed5-cached-mix-protocol.md').read_bytes()).hexdigest()
with (here/'tensor-fixed5-cached-mix.jsonl').open('w') as dest:
    for line in panel.decode().splitlines():
        name,s=line.split()
        if name not in identifiers: continue
        n=int(s);tic=process_time_ns()
        ring=engine['Algebra'](n,0,False,False)
        m=ring.solve([ring.elem(v) for v in (1,0,0,0,0,-1)],2,1,0)
        build=process_time_ns()-tic; steps=[]
        for k in range(1,257):
            vals=compress(ring,m,2,f'cached-fixed-five/v1/{n}/{k}')
            factors=sorted({v for v in vals if 1<v<n and n%v==0})
            steps.append([k,*vals,process_time_ns()-tic])
        total=process_time_ns()-tic
        print(json.dumps(dict(name=name,n=n,matrix=m,build_cpu_ns=build,steps=steps,total_cpu_ns=total,protocol=protocol),
                         separators=(',',':')),file=dest,flush=True)
