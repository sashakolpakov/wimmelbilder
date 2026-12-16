"""Replay all 40 holdout controls with the low-product scalar optimization."""
import json
from pathlib import Path
from runpy import run_path
from hashlib import sha256

HERE=Path(__file__).resolve().parent
fast=run_path(str(HERE/'tensor-diagonal-fast.py'))
base=fast['ENGINE']
source=base['BASE']
for family,module in [('bielliptic','tensor-diagonal-cartier-repeat.py'),('three','tensor-three-cyclotomic.py')]:
    rules=run_path(str(HERE/module))['models']
    protocol_file='tensor-diagonal-cartier-repeat-protocol.md' if family=='bielliptic' else 'tensor-three-cyclotomic-protocol.md'
    digest=sha256((HERE/protocol_file).read_bytes()).hexdigest()
    out=HERE/f'tensor-diagonal-fast-repeat-{family}.jsonl'
    with out.open('w') as fp:
        for line in (HERE/'tensor-diagonal-cartier-repeat.tsv').read_text().splitlines():
            name,nn=line.split(); n=int(nn)
            arcs=[(0,0,0),(0,1,0)]+[tuple(source['uniform'](n,f'formal/arcs/{i}/{v}') for v in ('D','c0','c1')) for i in range(2)]
            reports=[]
            for d,c0,c1 in arcs:
                row=dict(D=d,c0=c0,c1=c1)
                for label,model in rules.items():
                    row[label]=fast['one'](n,d,(c0,c1),model)
                if family=='three':
                    from math import gcd
                    v=row['diagonal'];v['first_row_gcd']=gcd(n,*v['matrix'][0],*v['matrix'][1])
                reports.append(row)
            print(json.dumps(dict(name=name,n=n,protocol_sha256=digest,arcs=reports),
                             separators=(',',':')),file=fp,flush=True)
