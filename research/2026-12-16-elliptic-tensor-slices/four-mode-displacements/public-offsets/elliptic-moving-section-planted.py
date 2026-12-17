"""Independent dense product-grid evaluation at the same exponent that split each structured control."""
import json
from functools import lru_cache
from hashlib import shake_256
from itertools import combinations,product
from math import gcd,isqrt,prod
from pathlib import Path
from time import process_time
import runpy
from flint import fmpz

here=Path(__file__).resolve().parent
source=runpy.run_path(str(here/'elliptic-moving-section.py'))


@lru_cache
def inverse_rows(n,spacings):
    bases=[]
    for d in spacings:
        f=pow(2*d,-1,n);h=pow(2*d*d,-1,n)
        bases.append(((0,1,0),(-f,0,f),(h,-2*h,h)))
    indices=list(product(range(3),repeat=len(spacings)))
    return [[(k, v%n) for k,cell in enumerate(indices) if (v:=prod(basis[e][j] for basis,e,j in zip(bases,mon,cell)))!=0] for mon in indices]


def native(n,B,C):
    ring=fmpz(n)
    powers={k:int(pow(fmpz(C+k),B*n,ring)) for k in range(-18,19)}
    hits=[]
    for shift in source['offsets']:
        for axes,ds,grid in source['grids']:
            additive=[shift+d for d in grid]
            values=[powers[z] for z in additive]
            rows=inverse_rows(n,ds)
            for j in range(8):
                cc=[sum(w*values[k] for k,w in row)%n for row in rows]
                for name,v in source['engine']['tensor']['scores'](cc,len(axes),n).items():
                    g=gcd(n,v)
                    if g!=1:hits.append(dict(center_offset=shift,axes=''.join(map(str,axes)),j=j,mode=name,gcd=str(g)))
                values=[v*(C+z)%n for z,v in zip(additive,values)]
    return hits


def run_case(row,n,B):
    start=process_time()
    center1=[]
    for axes,v in row['values'].items():
        for mode,events in v.items():
            for j,g in events:
                assert n%int(g)==0
                if 1<int(g)<n:center1.append((axes,mode,j,g))
    assert center1 and all(x[0]=='0123' for x in center1)
    k=isqrt(n)
    h=shake_256(f'four-split-curves-center-movement-v1:{n}'.encode()).digest((k.bit_length()+127)//8)
    hc=k//2+int.from_bytes(h,'big')%(k+1)
    lists=[native(n,B,v) for v in (k,hc)]
    scalar=gcd(n,int(pow(fmpz(2),B*n-5,fmpz(n)))-1)
    assert all(n%int(ev['gcd'])==0 for evs in lists for ev in evs) and 1<scalar<n and n%scalar==0
    inverse_rows.cache_clear()
    return dict(n=str(n),B=str(B),center1=center1,sqrt=lists[0],hash=lists[1],matched_scalar=str(scalar),cpu_s=round(process_time()-start,6))


if __name__=='__main__':
    rows=[]
    for name in ('elliptic-four-balanced-structured','elliptic-four-balanced-power-planted'):
        for s in (here/(name+'.jsonl')).read_text().splitlines():
            r=json.loads(s)
            data=r.get('runs',[r])[-1];B=int(data.get('B',1));n=int(r['n'])
            rows.append(dict(id=r['id'],**run_case(data,n,B)))
    (here/'elliptic-moving-section-planted.json').write_text(json.dumps(rows,indent=1)+'\n')
    print([(r['id'],len(r['sqrt']),len(r['hash']),int(r['matched_scalar']).bit_length()) for r in rows])
