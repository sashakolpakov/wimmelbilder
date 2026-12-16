"""Produce a nonidentity certificate for every isqrt-center determinant test."""
from hashlib import sha256
from math import factorial, gcd, prod
from pathlib import Path
from runpy import run_path
import json

from flint import fmpz_poly

here=Path(__file__).resolve().parent
core=run_path(str(here/'elliptic-four-pencil.py'))


def integer_tensor(c,weights,m):
    v=[1]+[0]*15
    for _ in range(m):
        new=[c*x for x in v]
        for i,(w,d) in enumerate(zip(weights,core['RADICANDS'])):
            bit=1<<i
            for j,x in enumerate(v):
                new[j^bit]+=w*x*(d if j&bit else 1)
        v=new
    return v


def certify(c):
    all_factors=[]
    for m in core['POWERS']:
        a=integer_tensor(c,(1,1,1,1),m)
        b=integer_tensor(c+1,(1,2,3,5),m+3)
        polys=[]
        for partition in core['PARTS']:
            A,B=core['flatten'](a,partition),core['flatten'](b,partition)
            v=[int((A+t*B).det()) for t in range(5)]
            f,ff=fmpz_poly([]),fmpz_poly([1])
            for k in range(5):
                assert v[0]%factorial(k)==0
                f+=ff*(v[0]//factorial(k))
                ff*=fmpz_poly([-k,1])
                v=[z-y for y,z in zip(v,v[1:])]
            assert f(-1)==(A-B).det() and f[4]==B.det()
            polys.append(f)
            all_factors.extend([int(f(t)) for t in (0,1,-1)]+[int(f[4]),int(f.discriminant())])
        assert polys[0]-polys[1]+polys[2]==0
        all_factors.append(int(polys[0].resultant(polys[1])))
    return all_factors


for center in range(1,20):
    factors=certify(center)
    if all(factors):
        break
else:
    raise ValueError('No common nonidentity certificate in the scheduled centers')
D=abs(prod(factors))
results={}
for family in ('hard','known','balanced','fresh','constructed'):
    rows=json.loads((here/f'elliptic-four-pencil-{family}.json').read_text())['rows']
    vals=[gcd(D,int(r['n'])) for r in rows]
    results[family]=dict(inputs=len(rows),unit=sum(g==1 for g in vals),
        nonunits=[(r['id'],str(g)) for r,g in zip(rows,vals) if g>1])
receipts=dict(center=center,nonzero_values=len(factors),certificate_bits=D.bit_length(),
              sha256=sha256(D.to_bytes((D.bit_length()+7)//8,'big')).hexdigest(),
              root_bound=sum(38*(4*m+4) for m in core['POWERS']),panels=results)
(here/'elliptic-four-pencil-incidence.json').write_text(json.dumps(receipts,indent=1)+'\n')
print(receipts)
