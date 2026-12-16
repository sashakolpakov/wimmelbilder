"""Independent composite-ring verification of every hash and gcd at the moving chart."""
from collections import Counter
from hashlib import sha256
import json
from math import comb, gcd, isqrt
from pathlib import Path
from time import process_time
from flint import fmpz_mat, fmpz_mod_poly_ctx


def main():
    raw=Path(__file__).with_name('tensor-adaptive-moving-prefix.jsonl')
    rows=[json.loads(line) for line in raw.read_text().splitlines()]
    assert len(rows)==100
    start=process_time()
    bypanel={}
    for r in rows:
        n=int(r['n']);d=r['d'];g=(d-1)//2;center=isqrt(n);H=r['cap']
        assert str(center)==r['c'] and H==256
        ring=fmpz_mod_poly_ctx(n)
        coeff=[comb(d+1,j)*pow(-center,j,n)%n for j in range(d+2)]
        coeff[d]-=1;coeff[d+1]+=center
        polynomial=ring(coeff);G=ring.one();depth=1;half=pow(2,-1,n)
        while depth<H+1:
            depth=min(2*depth,H+1)
            G=G.mul_low(3-polynomial.mul_low(G.mul_low(G,depth),depth),depth)*half
        assert polynomial.mul_low(G.mul_low(G,depth),depth)==ring.one()
        vals=[int(G[m]) for m in range(H+1)]
        assert sha256(','.join(map(str,vals)).encode()).hexdigest()==r['coefficient_sha256']
        hits=[]
        for m,v in enumerate(vals[1:],1):
            a=gcd(n,v)
            if 1<a<n:hits.append(dict(kind='bin',index=m,divisor=str(a)))
        h=1;dets=[]
        while h*g<=H:
            flat=[vals[h*i-j] if h*i>=j else 0 for i in range(1,g+1) for j in range(1,g+1)]
            a=gcd(n,int(fmpz_mat(g,g,flat).det()));dets.append([h,str(a)])
            if 1<a<n:hits.append(dict(kind='determinant',index=h,divisor=str(a)))
            h*=2
        assert r['dets']==dets and r['proper']==hits
        totals=bypanel.setdefault(r['panel'],Counter())
        totals.update(rows=1,coefficients=H,determinants=len(dets),proper_divisions=len(hits),splits=bool(hits))
    result=dict(raw_sha256=sha256(raw.read_bytes()).hexdigest(),summary=bypanel,replay_cpu=process_time()-start)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=1))

if __name__=='__main__':main()
