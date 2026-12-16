"""Exact modulus-only prefix scan of the same adaptive sections and rational chart."""

from hashlib import sha256
import json
from math import comb, gcd
from pathlib import Path
from time import process_time

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
LIMIT = 4096


def scan(n, d):
    tick = process_time()
    g = (d-1)//2
    ctx = fmpz_mod_poly_ctx(n)
    # (1-U)^(d+1) - U^d (1-U) in genus g at c=1.
    coeffs = [(-1)**i*comb(d+1,i) for i in range(d+2)]
    coeffs[d] -= 1
    coeffs[d+1] += 1
    polynomial = ctx(coeffs)
    series = polynomial.inverse_sqrt_trunc(LIMIT+1)
    assert polynomial.mul_low(series.mul_low(series,LIMIT+1),LIMIT+1) == ctx.one()
    values = [int(series[i]) for i in range(LIMIT+1)]
    hits = []
    full_zeros = 0
    for start in range(1,LIMIT+1,64):
        block = values[start:start+64]
        prod = fmpz(1)
        for v in block:
            if v:
                prod = (prod*v)%n
        full_zeros += block.count(0)
        if gcd(int(prod),n)>1:
            for j,v in enumerate(block,start):
                a=gcd(v,n)
                if 1<a<n:
                    assert n%a==0
                    hits.append(dict(kind="coefficient",index=j,divisor=str(a)))
    dets=[]
    index=1
    while g*index<=LIMIT:
        m=fmpz_mat(g,g,[values[i*index-j] if i*index>=j else 0
                        for i in range(1,g+1) for j in range(1,g+1)])
        residue=int(m.det()%n)
        a=gcd(n,residue)
        dets.append([index,str(a)])
        if 1<a<n:
            assert n%a==0
            hits.append(dict(kind="determinant",index=index,divisor=str(a)))
        index *= 2
    return dict(coefficient_limit=LIMIT,full_zeros=full_zeros,
                coefficient_sha256=sha256(','.join(map(str,values)).encode()).hexdigest(),
                determinant_gcds=dets,hits=hits,cpu=process_time()-tick)


if __name__=='__main__':
    rows=json.loads((HERE/'tensor-adaptive-prime-section-size.json').read_text())
    rows += [dict(panel='holdout16',name=r['name'],n=r['n'],degree=r['chosen']['degree'])
             for r in map(json.loads,(HERE/'tensor-adaptive-holdout.jsonl').read_text().splitlines())]
    with (HERE/'tensor-adaptive-low-index.jsonl').open('w') as out:
        for row in rows:
            values=scan(int(row['n']),row['degree'])
            print(json.dumps(dict(panel=row['panel'],name=row['name'],n=str(row['n']),
                                  degree=row['degree'],**values),separators=(',',':')),file=out,flush=True)
