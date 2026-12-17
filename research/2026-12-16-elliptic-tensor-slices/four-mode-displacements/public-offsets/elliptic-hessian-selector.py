"""Blindly test three binomial sections on exactly the four registered raw curves."""
import argparse,csv,hashlib,json,sys
from pathlib import Path
from runpy import run_path
from time import process_time,perf_counter
from flint import fmpz, fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
FOUR=run_path(str(HERE/'elliptic-hessian-four.py'))
PARTITIONS=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))

def origins(n,w):
    res=[FOUR['curve'](n,s,1,w) for s in range(4)]
    return [v for v,g in res],[g for v,g in res]

def choices(n):
    ranks=sorted(range(3),key=lambda a:(hashlib.sha256(f"Hessian selector hash/v1|{n}|{a}".encode()).digest(),a))
    signs=[];divisors=[]
    for s in range(4):
        x,y=[FOUR['TWO']['draw'](n,s,t) for t in ['x','y']]
        b=fmpz((y*y-x**3)%n)
        sign=int(b.jacobi(n));signs.append(sign)
        if sign==0:
            g=int(b.gcd(n))
            if 1<g<n:divisors.append(str(g))
    costs=[abs(sum(signs[i] for i in l)-sum(signs[i] for i in r)) for l,r in PARTITIONS]
    return signs,ranks[0],(ranks[0] if 0 in signs else min(ranks,key=lambda a:costs[a])),divisors

def solve(label,n,w):
    cpu=process_time();wall=perf_counter()
    signs,hashed,selected,g0=choices(n)
    jacobi_cpu=process_time()-cpu;cpu=process_time()
    sets,guards=origins(n,w)
    prep_cpu=process_time()-cpu
    ring=fmpz_mod_poly_ctx(n);sections=[]
    for a,b in PARTITIONS:
        t=process_time()
        left=FOUR['Side'](n,ring,a,sets);right=FOUR['Side'](n,ring,b,sets)
        result=FOUR['compare'](left,right)
        sections.append(dict(witness=result,distinct_counts=[len(left.entries),len(right.entries)],cpu=process_time()-t))
    return dict(id=label,n=str(n),width=w,signs=signs,hashed=hashed,selected=selected,guard_from_symbol=g0,guards=guards,
                lengths=[len(v) for v in sets],sections=sections,jacobi_cpu=jacobi_cpu,prep_cpu=prep_cpu,wall=perf_counter()-wall)

def panels(group):
    if group in ('fresh','matched'):
        fname='elliptic-hessian-selector-fresh.tsv' if group=='fresh' else 'elliptic-large-balanced.tsv'
        return [(label,int(raw)) for label,raw in (l.split() for l in (HERE/fname).read_text().splitlines())]
    with (HERE/'elliptic-hessian-four-inputs.tsv').open() as f:
        cohort={'hard':'hard','known':'historical RSA','prior':'fresh balanced'}[group]
        return [(r['id'],int(r['n'])) for r in csv.DictReader(f,delimiter='\t') if r['cohort']==cohort]

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--group',choices=['fresh','prior','hard','known','matched'],required=True)
    parser.add_argument('--shard',type=int,default=0)
    parser.add_argument('--shards',type=int,default=1)
    args=parser.parse_args()
    rows=panels(args.group);width=64 if args.group in ('fresh','prior') else 32
    prefix=f'elliptic-hessian-selector-{args.group}-{args.shard}of{args.shards}.jsonl'
    h=hashlib.sha256((HERE/'elliptic-hessian-selector-protocol.md').read_bytes()).hexdigest()
    with (HERE/prefix).open("w") as out:
        for i,(label,n) in enumerate(rows):
            if i%args.shards!=args.shard:continue
            row=solve(label,n,width);row.update(cohort=args.group,protocol_sha256=h)
            print(json.dumps(row,separators=(',',':')),file=out,flush=True)
            if args.group in ('hard','matched','known') and (any(z['witness'] for z in row['sections']) or any(1<int(e[2])<n for s in row['guards'] for e in s)):
                print('SPLIT',args.group,label,prefix,flush=True)
    print('complete',prefix,flush=True)

if __name__=='__main__':main()
