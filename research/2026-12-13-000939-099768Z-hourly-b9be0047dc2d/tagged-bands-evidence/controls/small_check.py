import json
from math import gcd
from flint import arb,acb,ctx,fmpz
from tagged import directed_global

ctx.prec=192
rows=[]
for n in (35,675):
    delta=next(t for t in range(2,n) if fmpz(t).jacobi(n)==-1)
    roots=[x for x in range(n) if x*(x-1)%n==0]
    selected=[h for h in range(n) if h*(h-2)%n==0 and 1<gcd(h,n)<n and fmpz(delta).jacobi(gcd(h,n))==1]
    assert len(selected)==1
    h=selected[0]
    e=[acb(arb(2*k)/n).exp_pi_i() for k in range(n)]
    vals=[(1+abs(sum((e[2*k*x%n] for x in roots),acb(0)))**2).log()/2 for k in range(n)]
    truth=abs(sum((e[-k*h%n]*v for k,v in enumerate(vals)),acb(0))/n)**2
    for bits in (12,24):
        out=directed_global(n,delta,bits)
        assert 1<out["factor"]<n and n%out["factor"]==0
        error=abs(truth-arb(out["mass"]))
        assert error<arb(out["error"]) and arb(out["error"])<arb(2)**(-bits)
        rows.append(dict(n=n,delta=delta,selected=h,bits=bits,factor=out["factor"],
                         actual_floor_nano=int((truth*10**9).floor().unique_fmpz()),
                         difference_ceiling_femto=int((error*10**15).ceil().unique_fmpz())))
print(json.dumps(rows,indent=2,sort_keys=True))
