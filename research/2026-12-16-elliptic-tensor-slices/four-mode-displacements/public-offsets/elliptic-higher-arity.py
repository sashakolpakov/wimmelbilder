"""Batch full section search on four, six, eight, twelve and twenty curves."""
import argparse
from hashlib import sha256
import json
from math import prod
from pathlib import Path
from runpy import run_path
from time import process_time

from flint import fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
base = run_path(str(HERE/'elliptic-hessian-four.py'))
ARITIES = (4,6,8,12,20)


def scan(n, arity, bits, first_lane=0):
    start = process_time()
    half = arity//2
    floor, extra = divmod(bits,half)
    widths = [1 << (floor + (i < extra)) for i in range(half)]*2
    assert min(widths)>=2 and prod(widths)==1 << (2*bits)
    lanes = [base['curve'](n,first_lane+i,1,w) for i,w in enumerate(widths)]
    vals, events = zip(*lanes)
    ring = fmpz_mod_poly_ctx(n)
    left = base['Side'](n,ring,tuple(range(half)),vals)
    right = base['Side'](n,ring,tuple(range(half,arity)),vals)
    witness = base['compare'](left,right)
    return dict(widths=widths, lengths=list(map(len,vals)), guards=events,
                distinct=[len(left.entries),len(right.entries)],
                global_common=len(left.entries.keys() & right.entries.keys()),
                witness=witness, cpu_s=round(process_time()-start,6))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('panel',type=Path)
    parser.add_argument('bits',type=int,choices=(10,12))
    parser.add_argument('out',type=Path)
    parser.add_argument('--shards',type=int,default=1)
    parser.add_argument('--shard',type=int,default=0)
    args=parser.parse_args()
    data=args.panel.read_bytes()
    digest=sha256(data).hexdigest()
    with args.out.open('x') as out:
        for i,line in enumerate(data.decode().splitlines()):
            if i%args.shards!=args.shard:
                continue
            name,num=line.split()
            row=dict(id=name,n=num,panel_sha256=digest,bits=args.bits,
                     scans={j:scan(int(num),j,args.bits) for j in ARITIES})
            print(json.dumps(row,separators=(',',':')),file=out,flush=True)
            if args.bits == 10 and any(r['witness'] for r in row['scans'].values()):
                print(name,[(k,r['witness']) for k,r in row['scans'].items() if r['witness']],flush=True)
