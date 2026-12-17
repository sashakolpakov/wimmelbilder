"""Select prime pairs by primality and the prescribed balanced progression; independently replay the four congruent-number curves."""
from hashlib import shake_256
from itertools import combinations
from math import gcd
from pathlib import Path
from time import process_time
import json
import runpy
import sys
from sympy import isprime,primerange

here=Path(__file__).resolve().parent
m=runpy.run_path(str(here/'elliptic-four-curve.py'))
SMALL=tuple(primerange(13,10000))
SPACING=9240
ORIGIN=1849


def generate():
    start=process_time()
    with (here/'elliptic-four-balanced-structured.tsv').open('x') as panel,(here/'elliptic-four-balanced-structured-key.tsv').open('x') as key:
        for bits in (233,521,1023):
            rng=shake_256(f'tensor-balanced-four-rational-v1-{bits}'.encode()).digest(bits//8+16)
            target=(1<<(bits-1))+int.from_bytes(rng,'big')%(1<<(bits-2))
            p=ORIGIN+((target-ORIGIN)//SPACING)*SPACING
            ok=False
            while not ok:
                q=(3*p+7)//2
                alive=bytearray([1])*32768
                for ell in SMALL:
                    for i,step in ((p,SPACING),(q,3*SPACING//2)):
                        j=-i*pow(step,-1,ell)%ell
                        alive[j::ell]=bytes(len(alive[j::ell]))
                for k,val in enumerate(alive):
                    if not val:continue
                    r,s=p+k*SPACING,q+k*(3*SPACING//2)
                    if isprime(r) and isprime(s):
                        ok=True
                        print(f'balanced-{bits}',r*s,sep='\t',file=panel,flush=True)
                        print(f'balanced-{bits}',r,s,sep='\t',file=key,flush=True)
                        break
                p+=len(alive)*SPACING
    print('generated',process_time()-start)


def solve_one(label,n,multiplier=1):
    # All four curves have globally rational abscissas, so tensor evaluation
    # is diagonal in the product grid; use exact inverse Vandermonde transforms.
    saved={}; ds=(1,2,3,4);start=process_time()
    powers={u:pow(u,multiplier*n,n) for u in range(-9,12)}
    import itertools
    for k in range(1,5):
        for indices in combinations(range(4),k):
            widths=[ds[i] for i in indices];powers_k={}
            positions=list(itertools.product(range(3),repeat=k))
            values={idx:1+sum(width*(t-1) for t,width in zip(idx,widths)) for idx in positions}
            raw={idx:powers[u] for idx,u in values.items()}
            for off in range(8):
                arr=dict(raw)
                for j,d in enumerate(widths):
                    new={};inv1=pow(2*d,-1,n);inv2=pow(2*d*d,-1,n)
                    for idx in positions:
                        if idx[j]:continue
                        i1=idx[:j]+(1,)+idx[j+1:];i2=idx[:j]+(2,)+idx[j+1:]
                        neg,zero,pos=arr[idx],arr[i1],arr[i2]
                        new[idx]=zero;new[i1]=(pos-neg)*inv1%n;new[i2]=(pos+neg-2*zero)*inv2%n
                    arr=new
                for mode,score in m['scores']([arr[i] for i in positions],k,n).items():
                    g=gcd(score,n)
                    if g!=1:powers_k.setdefault(mode,[]).append([off,str(g)])
                raw={idx:v*values[idx]%n for idx,v in raw.items()}
            saved[''.join(map(str,indices))]=powers_k
    return dict(id=label,n=str(n),values=saved,scalar_gcd=str(gcd(pow(2,multiplier*n-5,n)-1,n)),cpu_s=round(process_time()-start,6))


if __name__=='__main__':
    if sys.argv[1]=='generate':generate()
    elif sys.argv[1]=='solve':
        with (here/'elliptic-four-balanced-structured.jsonl').open('x') as f:
            for line in (here/'elliptic-four-balanced-structured.tsv').read_text().splitlines():
                tag,v=line.split()
                print(json.dumps(solve_one(tag,int(v))),file=f,flush=True)
