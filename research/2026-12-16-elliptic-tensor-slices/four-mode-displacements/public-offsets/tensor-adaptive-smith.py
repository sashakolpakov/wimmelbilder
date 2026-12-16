"""Modulus-only true rank terminal on the original matrix over Z/N."""
from pathlib import Path
from hashlib import sha256
from runpy import run_path
from math import gcd
from time import process_time
import json
from flint import fmpz_mat
here=Path(__file__).resolve().parent
policy=run_path(str(here/'tensor-adaptive-prime-section.py'));engine=policy['ENGINE']
tsv=(here/'tensor-adaptive-holdout.tsv').read_bytes()
assert sha256(tsv).hexdigest()=='fb55919d654d91041ec0a9c568668b0e48cc7ce5a259b009115b7a9a716b6d1b'
proto=sha256((here/'tensor-adaptive-smith-protocol.md').read_bytes()).hexdigest()

def solve(n,d,guard):
    if guard!=1 or d is None:
        return dict(degree=d,guard=guard,charts=[])
    g=(d-1)//2;out=[]
    for D,c0,c1 in engine['arcs'](n):
        tick=process_time()
        ring=engine['Algebra'](n,D,False,bool(c1)); q=[ring.elem(z) for z in [1]+[0]*(d-1)+[-1]]
        E=ring.solve(q,g,c0,c1)
        build=process_time()-tick
        if c1:
            h=2*g; M=[[0]*h for _ in range(h)]
            for flat,(a,b) in enumerate(E):
                i,j=divmod(flat,g);r,c=2*i,2*j
                M[r][c],M[r][c+1],M[r+1][c],M[r+1][c+1]=a,(D*b)%n,b,a
        else:
            h=g;M=[[E[i*g+j][0] for j in range(g)] for i in range(g)]
        S=fmpz_mat(M).snf()
        inv=[int(S[i,i]) for i in range(h)]
        assert all(v>=0 for v in inv) and all((a==b==0 or a>0 and b%a==0) for a,b in zip(inv,inv[1:]))
        gs=[gcd(n,v) for v in inv];splits=[v for v in gs if 1<v<n]; assert all(n%v==0 for v in splits)
        out.append(dict(parameters=[D,c0,c1],M=M,invariant_factors=inv,gcds=gs,rank_factors=sorted(set(splits)),
             scalar_entries=([gcd(n,z[0]) for z in E] if D==c0==c1==0 else []),build_cpu=build,total_cpu=process_time()-tick))
    return dict(degree=d,guard=guard,charts=out)

with (here/'tensor-adaptive-smith.jsonl').open('w') as f:
    for line in tsv.decode().splitlines():
        name,ss=line.split();n=int(ss)
        out=[];tic=process_time()
        for d,guard in (policy['choose'](n),(5,gcd(n,6*5*(2**5-1)*((3**5-1)//2)))):
            out.append(solve(n,d,guard))
        print(json.dumps(dict(name=name,n=n,chosen=out[0],fixed5=out[1],cpu=process_time()-tic,protocol=proto),separators=(',',':')),file=f,flush=True)
