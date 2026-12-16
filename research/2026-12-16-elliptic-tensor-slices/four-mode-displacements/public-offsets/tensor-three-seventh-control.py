"""Compute the three cubic source curves of the descended seventh-root presentation."""
import csv,json,time
from hashlib import sha256
from pathlib import Path
from runpy import run_path
R=run_path(str(Path(__file__).with_name('tensor-four-cyclotomic.py'))); A=R['Algebra']; HERE=R['HERE']; arcs=R['arcs']; gcd=R['gcd']
with (HERE/'tensor-three-seventh-control.jsonl').open('w') as out:
    for name,nn in csv.reader((HERE/'tensor-diagonal-cartier-repeat.tsv').open(),delimiter='\t'):
        n=int(nn); records=[]; start=time.process_time()
        for D,c0,c1 in arcs(n):
            B=A(n,D,True,bool(c1));q=[]
            for h,t in [(1,0),(-1,-1),(1,1),(-1,0)]:
                w=B.elem(h);w[1]=t;q.append(w)
            v=B.solve(q,1,c0,c1)[0]
            vs=[B.conjugate(v,j) for j in range(3)]
            norm=B.mult(B.mult(vs[0],vs[1]),vs[2]);assert all(w==0 for j,w in enumerate(norm) if j%3)
            records.append(dict(D=D,c0=c0,c1=c1,conjugates=vs,ideals=[gcd(n,*w) for w in vs],norm=norm[::3],norm_gcd=gcd(n,*norm)))
        print(json.dumps(dict(name=name,n=n,guard=gcd(14,n),arcs=records,cpu=time.process_time()-start),separators=(',',':')),file=out,flush=True)
