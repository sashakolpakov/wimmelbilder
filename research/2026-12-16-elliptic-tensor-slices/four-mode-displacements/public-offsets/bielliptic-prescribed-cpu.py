"""Give scalar intervals the per-modulus CPU consumed by both marked-point searches."""
import argparse
from hashlib import sha256
import itertools
import json
from pathlib import Path
from runpy import run_path
from time import process_time

HERE=Path(__file__).resolve().parent
SOLVER=run_path(str(HERE/'bielliptic-prescribed-bsgs.py'))


def main():
    args=argparse.ArgumentParser()
    args.add_argument('panel',choices=['hard','matched','known','holdout'])
    group=args.parse_args().panel
    rows=[json.loads(l) for l in (HERE/f'bielliptic-prescribed-bsgs-{group}.jsonl').read_text().splitlines()]
    assert len(rows)==(160 if group=='holdout' else 28)
    ph=sha256((HERE/'bielliptic-prescribed-cpu-protocol.md').read_bytes()).hexdigest()
    with (HERE/f'bielliptic-prescribed-cpu-{group}.jsonl').open('w') as fp:
        for row in rows:
            n,m=int(row['n']),row['M']
            cfg=SOLVER['BASE']['setup'](n);d=cfg['D']
            budget=row['natural']['cpu']+row['B']['cpu']
            tic=process_time()
            table=SOLVER['scalar_table'](n,d,m)
            prep=process_time()-tic
            hits=[]
            for lane in itertools.count():
                scan=SOLVER['scalar_interval'](n,d,m,table,lane)
                elapsed=process_time()-tic
                if lane<2:
                    assert scan['hits']==[tuple(v) for v in row['scalars'][lane]['hits']]
                if elapsed>budget:
                    break
                if scan['hits']:
                    hits.append([lane,scan['hits']])
            print(json.dumps(dict(name=row['name'],n=row['n'],D=d,M=m,budget=budget,setup=prep,
                                  completed=lane,hits=hits,last_overrun_hits=scan['hits'],
                                  total_with_overrun=elapsed,protocol_sha256=ph),separators=(',',':')),
                  file=fp,flush=True)


if __name__=='__main__':
    main()

