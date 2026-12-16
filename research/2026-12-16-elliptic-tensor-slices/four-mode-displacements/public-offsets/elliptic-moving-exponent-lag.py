"""The rational four-cubic tensor at N ± isqrt(N), with all eight offsets and corresponding scalar comparators."""
import argparse
import json
import runpy
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path
from time import process_time

from flint import fmpz

here=Path(__file__).resolve().parent
tensor=runpy.run_path(str(here/'elliptic-four-curve.py'))
widths=(1,2,3,4)


def interpolate(values, spacings, n):
    result=values.copy()
    for j,s in enumerate(spacings):
        block=3**(len(spacings)-1-j)
        linear=pow(2*s,-1,n)
        quadratic=pow(2*s*s,-1,n)
        for i in range(0,len(values),3*block):
            for h in range(i,i+block):
                minus,zero,plus=[result[h+k*block] for k in range(3)]
                result[h]=zero
                result[h+block]=(plus-minus)*linear%n
                result[h+2*block]=(plus+minus-2*zero)*quadratic%n
    return result


def probes(n,power):
    modulus=fmpz(n)
    up={u:int(pow(fmpz(u),power,modulus)) for u in range(-9,12)}
    hits={}
    count=0
    for k in range(1,5):
        for axes in combinations(range(4),k):
            ds=[widths[j] for j in axes]
            grid=[1+sum(d*i for d,i in zip(ds,coord)) for coord in product((-1,0,1),repeat=k)]
            values=[up[u] for u in grid]
            rec={}
            for j in range(8):
                coeffs=interpolate(values,ds,n)
                for mode,v in tensor['scores'](coeffs,k,n).items():
                    g=gcd(n,v)
                    if g!=1:rec.setdefault(mode,[]).append([j,str(g)])
                    count+=1
                values=[u*v%n for u,v in zip(grid,values)]
            hits[''.join(map(str,axes))]=rec
    assert count==256
    return dict(values=hits,scalar_gcd=str(gcd(n,int(pow(fmpz(2),power-5,modulus))-1)))


def run(label,n):
    tick=process_time();r=isqrt(n)
    rows=[]
    for delta in (-r,r):
        data=probes(n,n+delta)
        data['lag']=str(delta)
        rows.append(data)
    return dict(id=label,n=str(n),runs=rows,cpu=round(process_time()-tick,6))


if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('panel',type=Path)
    args.add_argument('out',type=Path)
    opts=args.parse_args()
    with opts.out.open('x') as f:
        for l in opts.panel.read_text().splitlines():
            label,number=l.split()
            print(json.dumps(run(label,int(number)),separators=(',',':')),file=f,flush=True)
