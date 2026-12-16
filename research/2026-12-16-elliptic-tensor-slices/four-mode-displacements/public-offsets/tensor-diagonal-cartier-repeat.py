"""Run a new public pair of quartics against its simplest elliptic quotient."""
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE=Path(__file__).resolve().parent
engine=run_path(str(HERE/'tensor-diagonal-cartier.py'))
models={'plus':[1,-2,0,1,-2], 'minus':[1,-2,0,-1,2],
        'elliptic_quotient':[1,0,0,-1], 'diagonal':[1,0,0,0,0,0,-1]}
# Both source quartics have the same diagonal square factor (1−2x)^2.
engine['MODELS'].update(models)
if __name__=='__main__':
    protocol=sha256((HERE/'tensor-diagonal-cartier-repeat-protocol.md').read_bytes()).hexdigest()
    with (HERE/'tensor-diagonal-cartier-repeat.jsonl').open('w') as out:
        for line in (HERE/'tensor-diagonal-cartier-repeat.tsv').read_text().splitlines():
            name,nn=line.split();n=int(nn)
            print(json.dumps(dict(name=name,n=n,protocol_sha256=protocol,arcs=engine['run'](n,models)),
                             separators=(',',':')),file=out,flush=True)
