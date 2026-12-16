"""Fixed three-elliptic-curve diagonal and independent constituent controls."""
import json
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path

HERE=Path(__file__).resolve().parent
engine=run_path(str(HERE/'tensor-diagonal-cartier.py'))
models={'cyclotomic':[1,1,1,1,1], 'four_branches':[1,-10,35,-50,24],
        'three_branches':[1,-9,26,-24], 'diagonal':[1,0,0,0,0,-1]}
engine['MODELS'].update(models)

if __name__=='__main__':
    protocol=sha256((HERE/'tensor-three-cyclotomic-protocol.md').read_bytes()).hexdigest()
    for group,path in [('mixed','tensor-three-cyclotomic-small.tsv'),('repeat','tensor-diagonal-cartier-repeat.tsv')]:
        with (HERE/f'tensor-three-cyclotomic-{group}.jsonl').open('w') as fp:
            for line in (HERE/path).read_text().splitlines():
                name,nn=line.split();n=int(nn)
                rows=engine['run'](n,models)
                for v in rows:
                    row=v['diagonal']
                    row['first_row_gcd']=gcd(n,*row['matrix'][0],*row['matrix'][1])
                print(json.dumps(dict(name=name,n=n,arcs=rows,protocol_sha256=protocol),separators=(',',':')),
                      file=fp,flush=True)
    with (HERE/'tensor-three-cyclotomic-large.jsonl').open('w') as out:
        for group in ('known','matched','hard'):
            rows,ds=engine['BASE']['inputs'](group)
            for name,n in rows:
                print(json.dumps(dict(panel=group,name=name,n=str(n),residue_mod5=n%5,
                    deep_coefficient_evaluated=False,gcd_smooth=gcd(30,n),requested_top_index=str(2*n-1),
                    input_sha256=ds,protocol_sha256=protocol)),file=out)
