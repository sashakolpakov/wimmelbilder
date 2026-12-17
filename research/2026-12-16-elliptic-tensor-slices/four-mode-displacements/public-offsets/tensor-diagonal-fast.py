"""Faster scalar low-product Newton iteration; public degree and controls."""
from hashlib import sha256
import json
from math import comb,gcd
from pathlib import Path
from runpy import run_path
from time import process_time
from flint import fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
ENGINE=run_path(str(HERE/'tensor-diagonal-cartier.py'))
ORIGINAL=ENGINE['coeffs']
THREE=run_path(str(HERE/'tensor-three-cyclotomic.py'))['models']


def fast(n,d,c,q,g):
    if c[1]:
        return ORIGINAL(n,d,c,q,g)
    ring=fmpz_mod_poly_ctx(n);w=2*g+2
    terms=[0]*(w+1)
    for j,v in enumerate(q):
        for i in range(w-j+1):
            terms[j+i]=(terms[j+i]+v*comb(w-j,i)*pow(-c[0],i,n))%n
    polynomial=ring(terms);re=ring([1]);h=1;inv2=pow(2,-1,n)
    while h<g*n:
        h=min(2*h,g*n)
        re=re.mul_low(3-polynomial.mul_low(re.mul_low(re,h),h),h)*inv2
    vals=[int(re[i*n-j]) for i in range(1,g+1) for j in range(1,g+1)]
    val=(vals[0] if g==1 else vals[0]*vals[3]-vals[1]*vals[2])%n
    return dict(matrix=[(v,0) for v in vals],det=(val,0),gcd=gcd(n,val))


def one(n,d,c,model):
    tic=process_time()
    out=fast(n,d,c,model,1 if len(model)<=5 else 2)
    out['cpu']=process_time()-tic
    return out


def timings():
    res=[]
    for n in (4819,11021,22331):
        model=THREE['diagonal']; tic=process_time()
        a=ORIGINAL(n,0,(1,0),model,2); t=process_time()-tic
        b=one(n,0,(1,0),model); fast_time=b.pop('cpu')
        assert a==b
        res.append(dict(n=n,old=t,new=fast_time,speedup=t/fast_time,output=a))
    (HERE/'tensor-diagonal-fast-timings.json').write_text(json.dumps(res,indent=1)+'\n')


def synthesis():
    with (HERE/'cm-two-quartics-column-blind.jsonl').open('w') as fp:
        for cfg in map(json.loads,(HERE/'cm-two-quartics-small.jsonl').read_text().splitlines()):
            n=cfg['n']
            if cfg['status']=='constructed':
                arcs=[(0,0,0),(0,1,0)]+[tuple(ENGINE['BASE']['uniform'](n,f'formal/arcs/{i}/{s}') for s in ('D','c0','c1')) for i in range(2)]
                records=[]
                for d,c0,c1 in arcs:
                    v=one(n,d,(c0,c1),cfg['diagonal'])
                    records.append(dict(D=d,c0=c0,c1=c1,first_gcd=gcd(n,*v['matrix'][1]),
                                      second_gcd=gcd(n,*v['matrix'][3]),**v))
            else:
                records=[]
            print(json.dumps(dict(name=cfg['name'],n=n,status=cfg['status'],guard=cfg.get('divisor'),arcs=records),
                             separators=(',',':')),file=fp,flush=True)


def middle():
    with (HERE/'tensor-three-cyclotomic-middle.jsonl').open('w') as fp:
        for line in (HERE/'tensor-three-cyclotomic-middle.tsv').read_text().splitlines():
            name,num=line.split(); n=int(num)
            outputs={k:one(n,0,(1,0),v) for k,v in THREE.items()}
            print(json.dumps(dict(name=name,n=n,charts=outputs),separators=(',',':')),file=fp,flush=True)


if __name__=='__main__':
    import sys
    {'timings':timings,'synthesis':synthesis,'middle':middle}[sys.argv[1]]()
