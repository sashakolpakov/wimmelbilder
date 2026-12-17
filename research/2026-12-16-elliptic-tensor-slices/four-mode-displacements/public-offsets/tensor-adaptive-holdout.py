"""Isolated N-only calls to the frozen adaptive and fixed-degree policies."""
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path
from time import monotonic, process_time
import json

here=Path(__file__).resolve().parent
solver=here/'tensor-adaptive-prime-section.py'
solver_hash=sha256(solver.read_bytes()).hexdigest()
assert solver_hash=='8c040012720bfd0789bc95359e77b5096289f289be30d11378f5972596ca2e8d'
policy=run_path(str(solver))
inputs=(here/'tensor-adaptive-holdout.tsv').read_bytes()
assert sha256(inputs).hexdigest()=='fb55919d654d91041ec0a9c568668b0e48cc7ce5a259b009115b7a9a716b6d1b'
original_arcs=policy['ENGINE']['arcs']


def call(name,n,d,guard):
    arc_cpu=[]
    def timed_arcs(modulus):
        for chart in original_arcs(modulus):
            mark=process_time()
            yield chart
            arc_cpu.append(process_time()-mark)
    policy['ENGINE']['arcs']=timed_arcs
    try:
        result=policy['solve'](name,n,d,guard)
    finally:
        policy['ENGINE']['arcs']=original_arcs
    result['chart_cpu']=arc_cpu
    return result


with (here/'tensor-adaptive-holdout.jsonl').open('w') as dest:
    for line in inputs.decode().splitlines():
        name,nn=line.split(); n=int(nn); start=monotonic(); tick=process_time()
        adaptive=policy['choose'](n); select_cpu=process_time()-tick
        row={'name':name,'n':n,'chosen':call(name,n,*adaptive),'select_cpu':select_cpu}
        fixed=5
        row['fixed5']=call(name,n,fixed,gcd(n,6*fixed*(2**fixed-1)*((3**fixed-1)//2)))
        row['wall']=monotonic()-start
        print(json.dumps(row,separators=(',',':')),file=dest,flush=True)
