"""Four disjoint four-curve restarts supplement the already recorded first one."""
import argparse
import json
from pathlib import Path
from runpy import run_path

here=Path(__file__).resolve().parent
scan=run_path(str(here/'elliptic-higher-arity.py'))['scan']
parser=argparse.ArgumentParser()
parser.add_argument('receipt',type=Path)
parser.add_argument('out',type=Path)
args=parser.parse_args()
with args.out.open('x') as dest:
    for line in args.receipt.read_text().splitlines():
        row=json.loads(line)
        n=int(row['n'])
        runs={'0':row['scans']['4']}
        for offset in (4,8,12,16):
            runs[str(offset)]=scan(n,4,row['bits'],first_lane=offset)
            w=runs[str(offset)]['witness']
            if w:
                w['lanes']=[[offset+v for v in indices] for indices in w['lanes']]
        print(json.dumps(dict(id=row['id'],n=row['n'],runs=runs),separators=(',',':')),
              file=dest,flush=True)
