"""Compare nearby input-derived centers in a four-curve section with an equal-size hash center."""
import argparse
from hashlib import shake_256
from itertools import combinations, product
from math import gcd,isqrt
import json
from pathlib import Path
from time import process_time
import runpy

from flint import fmpz

here=Path(__file__).resolve().parent
engine=runpy.run_path(str(here/'elliptic-moving-exponent-lag.py'))
offsets=(0,-1,1,-2,2,-4,4,-8,8)
grids=[]
for size in (1,2,3,4):
    for axes in combinations(range(4),size):
        ds=tuple(i+1 for i in axes)
        displacements=[sum(x*d for x,d in zip(v,ds)) for v in product((-1,0,1),repeat=size)]
        grids.append((axes,ds,displacements))


def center_arm(n,center):
    start=process_time()
    mod=fmpz(n)
    powers={k:int(pow(fmpz(center+k),n,mod)) for k in range(-18,19)}
    guards=sorted({g for k in powers if 1<(g:=gcd(center+k,n))<n})
    settings=[]
    for offset in offsets:
        terms={}; count=0
        for axes,ds,shift in grids:
            addrs=[offset+i for i in shift]
            values=[powers[i] for i in addrs]
            sub={}
            for j in range(8):
                arr=engine['interpolate'](values,ds,n)
                for name,v in engine['tensor']['scores'](arr,len(ds),n).items():
                    g=gcd(n,v);count+=1
                    if g!=1:sub.setdefault(name,[]).append([j,str(g)])
                values=[v*(center+i)%n for v,i in zip(values,addrs)]
            terms[''.join(map(str,axes))]=sub
        assert count==256
        settings.append(dict(offset=offset,values=terms))
    return dict(center=str(center),numerical_setup_gcds=list(map(str,guards)),settings=settings,cpu=round(process_time()-start,6))


def solve(label,n):
    r=isqrt(n)
    h=shake_256(f'four-split-curves-center-movement-v1:{n}'.encode()).digest((r.bit_length()+127)//8)
    a=r//2+int.from_bytes(h,'big')%(r+1)
    return dict(id=label,n=str(n),sqrt=center_arm(n,r),hash=center_arm(n,a))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('panel',type=Path)
    ap.add_argument('receipt',type=Path)
    args=ap.parse_args()
    with args.receipt.open('x') as f:
        for line in args.panel.read_text().splitlines():
            label,number=line.split()
            print(json.dumps(solve(label,int(number)),separators=(',',':')),file=f,flush=True)
