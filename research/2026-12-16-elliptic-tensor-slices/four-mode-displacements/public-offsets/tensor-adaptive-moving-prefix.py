"""Independent binomial evaluation at the single moving chart c=floor(sqrt(N))."""

from collections import defaultdict
from hashlib import sha256
import json
from math import comb, gcd, isqrt
from pathlib import Path
from time import process_time

from flint import fmpz_mat

HERE=Path(__file__).resolve().parent
CAP=256


def run_one(n,d):
    start=process_time()
    g=(d-1)//2
    center=isqrt(n)
    powers=[1]
    for _ in range(CAP):
        powers.append(powers[-1]*center%n)
    weights=[comb(2*j,j)*pow(4,-j,n)%n for j in range(CAP//d+1)]
    vals=[sum(weights[j]*comb(m+g,d*j+g)*powers[m-d*j] for j in range(m//d+1))%n
          for m in range(CAP+1)]
    hits=[]
    for i,v in enumerate(vals[1:],1):
        a=gcd(n,v)
        if 1<a<n:
            hits.append(dict(kind='bin',index=i,divisor=str(a)))
    h=1
    dets=[]
    while g*h<=CAP:
        m=fmpz_mat(g,g,[vals[i*h-j] if i*h>=j else 0 for i in range(1,g+1)
                        for j in range(1,g+1)])
        a=gcd(n,int(m.det()))
        dets.append([h,str(a)])
        if 1<a<n:
            hits.append(dict(kind='determinant',index=h,divisor=str(a)))
        h*=2
    assert all(n%int(row['divisor'])==0 for row in hits)
    return dict(c=str(center),cap=CAP,dets=dets,proper=hits,
                coefficient_sha256=sha256(','.join(map(str,vals)).encode()).hexdigest(),
                cpu=process_time()-start)


if __name__=='__main__':
    rows=json.loads((HERE/'tensor-adaptive-prime-section-size.json').read_text())
    rows += [dict(panel='holdout16',name=r['name'],n=r['n'],degree=r['chosen']['degree'])
             for r in map(json.loads,(HERE/'tensor-adaptive-holdout.jsonl').read_text().splitlines())]
    stats=defaultdict(lambda:[0,0,0.])
    with (HERE/'tensor-adaptive-moving-prefix.jsonl').open('w') as dst:
        for r in rows:
            out=run_one(int(r['n']),r['degree'])
            stats[r['panel']][0]+=1
            stats[r['panel']][1]+=bool(out['proper'])
            stats[r['panel']][2]+=out['cpu']
            print(json.dumps(dict(panel=r['panel'],name=r['name'],n=str(r['n']),d=r['degree'],
                                  **out),separators=(',',':')),file=dst,flush=True)
    print(dict(stats))
