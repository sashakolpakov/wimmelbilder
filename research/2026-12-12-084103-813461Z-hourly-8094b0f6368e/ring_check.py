import json
from random import Random
from check import first_short,lift,inv,encode,decode,plane_point,on_plane,inverse_point
rng=Random(32610335)
out=[]
for n,parts in [(101**2,[(101,101**2)]),(29*101,[(29,29),(101,101)])]:
    data=[lift(first_short(p,rng),p,h,rng) for p,h in parts]
    crt=lambda vs:sum(v*(n//h)*inv(n//h,h) for v,(_,h) in zip(vs,parts))%n
    A,B,c,y0=[crt(d[j] for d in data) for j in (0,1,3,4)]
    bank=[tuple(crt(d[2][i][j] for d in data) for j in range(2)) for i in range(8)]
    co=encode(A,B,*bank[:2],c,y0,n)
    assert decode(co,n)==(A,B,*bank[:2],c,y0)
    for P in bank[2:]:
        z,err=plane_point(*bank[:2],P,c,y0,n)
        assert not err and on_plane(co,z,n) and inverse_point(*bank[:2],z,c,y0,n)==P
    for r in (1,2,3,5):
        aa=A*inv(r**2,n)%n;bb=B*inv(r**3,n)%n
        for x,y in bank:
            t=x*inv(r,n)%n;u=r*r*inv(y,n)%n
            assert (t**3+aa*t+bb)*u*u%n==r
    out.append({'N':n,'curve':[A,B],'bank':bank,'plane_coefficients':co})
print(json.dumps(out,indent=2))
