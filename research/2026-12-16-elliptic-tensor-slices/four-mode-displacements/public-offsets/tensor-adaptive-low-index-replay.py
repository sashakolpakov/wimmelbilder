"""Reconstruct every coefficient and modular divisor from an exact rational series."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from math import comb, gcd
from pathlib import Path
from time import process_time
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent


@lru_cache(None)
def scaled_series(degree, limit):
    # Integral b_m = 4^floor(m/d) [X^m]G; differentiate Q G^2 = 1 over Q.
    q = [(-1)**j * comb(degree+1,j) for j in range(degree+2)]
    q[degree] -= 1
    q[degree+1] += 1
    numerators = [1]
    for m in range(1,limit+1):
        exponent=m//degree
        total = -sum((2*m-j)*q[j]*(numerators[m-j] << (2*(exponent-(m-j)//degree)))
                     for j in range(1,min(m,degree+1)+1))
        value,remainder = divmod(total,2*m)
        assert remainder == 0 and value>0
        numerators.append(value)
    return numerators


def certificate(n, d, limit):
    g=(d-1)//2
    values=[]
    inv4,scale=pow(4,-1,n),1
    numerators=scaled_series(d,limit)
    for m,v in enumerate(numerators):
        if m and m%d==0:scale=scale*inv4%n
        values.append(v%n*scale%n)
    hits=[]; zeros=0
    for m,v in enumerate(values[1:],1):
        h=gcd(v,n)
        if h==n:zeros+=1
        elif h!=1:hits.append(dict(kind='coefficient',index=m,divisor=str(h)))
    dyadics=[];h=1
    while h*g<=limit:
        # Scale row i by 4^floor(ih/d), a unit modulo each odd N.
        entries=[]
        for i in range(1,g+1):
            for j in range(1,g+1):
                m=h*i-j
                entries.append((numerators[m] << (2*((h*i)//d-m//d)))%n if m>=0 else 0)
        v=gcd(n,int(fmpz_mat(g,g,entries).det()))
        dyadics.append([h,str(v)])
        if 1<v<n:hits.append(dict(kind='determinant',index=h,divisor=str(v)))
        h*=2
    return dict(coefficient_limit=limit,full_zeros=zeros,
                coefficient_sha256=sha256(','.join(map(str,values)).encode()).hexdigest(),
                determinant_gcds=dyadics,hits=hits)


def make():
    inputs=json.loads((HERE/'tensor-adaptive-prime-section-size.json').read_text())
    for s in (HERE/'tensor-adaptive-holdout.jsonl').read_text().splitlines():
        v=json.loads(s)
        inputs.append(dict(panel='holdout16',name=v['name'],n=v['n'],degree=v['chosen']['degree']))
    assert len(inputs)==100
    path=HERE/'tensor-adaptive-low-index-replay-rows.jsonl'
    with path.open('w') as dest:
        for row in inputs:
            tick=process_time();n=int(row['n']);d=row['degree']
            vals=certificate(n,d,4096)
            data=dict(n=str(n),panel=row['panel'],name=row['name'],degree=d,**vals,cpu=process_time()-tick)
            print(json.dumps(data,separators=(',',':')),file=dest,flush=True)
    print(path.name)


def compare():
    raw=HERE/'tensor-adaptive-low-index.jsonl'
    replay=HERE/'tensor-adaptive-low-index-replay-rows.jsonl'
    left=[json.loads(s) for s in raw.read_text().splitlines()]
    right=[json.loads(s) for s in replay.read_text().splitlines()]
    assert len(left)==len(right)==100
    totals={}
    for x,y in zip(left,right,strict=True):
        assert {k:v for k,v in x.items() if k!='cpu'}=={k:v for k,v in y.items() if k!='cpu'}, x['name']
        s=totals.setdefault(x['panel'],Counter())
        s.update(rows=1,coefficients=x['coefficient_limit'],determinants=len(x['determinant_gcds']),
                 proper_divisions=len(x['hits']),splits=bool(x['hits']),newton_cpu=x['cpu'],rational_replay_cpu=y['cpu'])
    result=dict(raw_sha256=sha256(raw.read_bytes()).hexdigest(), independent_sha256=sha256(replay.read_bytes()).hexdigest(),
                summary=totals,total_coefficients=sum(c['coefficients'] for c in totals.values()),
                total_determinants=sum(c['determinants'] for c in totals.values()))
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=1))

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--verify',action='store_true',help='Compare both complete records, including every coefficient digest.')
    if parser.parse_args().verify:compare()
    else:make()
