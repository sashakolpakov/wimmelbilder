"""Grade every scalar center at each known native prime where the tensor is one field."""
from pathlib import Path
import json
from math import gcd
from time import process_time
import runpy
from flint import fmpz_mod_poly_ctx

base=Path(__file__).resolve().parent
model=runpy.run_path(str(base/'elliptic-sixth-cross.py'))


def census(r,q):
    start=process_time()
    ctx=fmpz_mod_poly_ctx(r)
    C=ctx([0,1])
    zero=ctx([])
    one=ctx([1])

    def product(x,y):
        v=[zero]*7
        for i,a in enumerate(x):
            for j,b in enumerate(y):
                v[(i+j)%7]=v[(i+j)%7]+a*b
        return [v[i]-v[6] for i in range(6)]

    def power(x,m):
        v=[one]+[zero]*5
        while m:
            if m%2:
                v=product(v,x)
            m//=2
            if m:
                x=product(x,x)
        return v

    def linear(s):
        val=model['conjugate'](model['X']+model['Y'],s)
        out=[ctx([int(val[i])]) for i in range(6)]
        out[0]+=C
        return out

    A=product(linear(1),linear(5))
    B=product(linear(6),linear(2))
    degree=next(t for t in (1,2,3,6) if pow(r,t,7)==1)
    bounds={1:r-1,2:r+1,3:r*r+r+1,6:r*r-r+1}
    M=bounds[degree]
    n=r*q
    if degree==6:
        exponents=[gcd(q-pow(r,(j-1)%6,M),M) for j in range(6)]
    else:
        exponents=[gcd(M,x) for x in (n-1,n+1,n*n+n+1,n*n-n+1)]
    counts={}
    for g in exponents:
        if g not in counts:
            residual=[a-b for a,b in zip(power(A,g),power(B,g))]
            shared=zero
            for coeff in residual:
                shared=shared.gcd(coeff)
            assert not shared.is_zero() and shared.degree() <= 2*g
            if shared.degree():
                linear_roots=shared.gcd(C.pow_mod(r,shared)-C).degree()
            else:
                linear_roots=0
            counts[g]={'gcd_degree':shared.degree(),'centers':linear_roots}
    return dict(r=str(r),q=str(q),degree=degree,all_exponents={str(k):v for k,v in counts.items()},
                cpu_s=round(process_time()-start,6))


keys=json.loads((base.parent.parent/'cubic-reproducibility-audit/known-rsa/grading-key.json').read_text())
out=[]
for entry in keys:
    p,q=int(entry['p']),int(entry['q'])
    for r,s in ((p,q),(q,p)):
        row=census(r,s)
        row['id']=entry['challenge']
        out.append(row)
print(len(out),'axes; qualifying common coefficient factors',[(row['id'],g,v) for row in out for g,v in row['all_exponents'].items() if v['gcd_degree']])
(base/'elliptic-sixth-cross-centers.json').write_text(json.dumps(out,indent=1)+'\n')
