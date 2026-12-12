from itertools import product
from math import gcd
import json
from check import jac,least

def run():
 laws=sites=fills=positive=negative=walsh=qr=0;minimum=None;maxnum=0
 for n in (15,25,45,77,1009*1013):
  p=least(n);q=n//p
  for ell in (7,11,19,23,31,43):
   if n%ell==0:continue
   delta=jac(p,ell)
   squares=sorted({x*x%ell for x in range(1,ell)})
   for u in range(1,ell):
    if jac(u,ell)!=-jac(n,ell):continue
    A=n*u%ell
    for degree in range(1,6):
     z=0
     for y in range(1,ell):
      f=jac(y*(1+y)*(1+A*y),ell)
      z+=jac(y,ell)*(f**degree if f else 0)
     assert z==0;walsh+=1
    for R in squares:
     if R==1:continue
     B=A*R%ell
     K=sum(jac(y,ell)*jac(y*(1+y)*(1+A*y),ell)*jac(y*(1+y)*(1+B*y),ell) for y in range(1,ell))
     assert K%2==1 and K!=0
     nonzero=sum(bool(jac(y*(1+y)*(1+A*y),ell)*jac(y*(1+y)*(1+B*y),ell)) for y in range(1,ell))
     assert nonzero==ell-4
     numerator=0
     for a in range(1,ell):
      t=u*a*a%ell
      f=[jac((a+p)*(a+t*r*q),ell) for r in (1,R)]
      for z1,z2 in product((-1,1),repeat=2):
       f1=f[0] if f[0] else z1;f2=f[1] if f[1] else z2
       numerator+=jac(a,ell)*f1*f2;fills+=1
      sites+=1
     assert numerator==4*delta*K
     laws+=1;positive+=int(K>0);negative+=int(K<0)
     minimum=abs(K) if minimum is None else min(minimum,abs(K));maxnum=max(maxnum,abs(K))
   if (n,p,q) in ((15,3,5),(77,7,11)):
    sq={a*a%n for a in range(n) if gcd(a,n)==1}
    pred=jac(-ell,n)==1 and delta==1
    assert ((-ell)%n in sq)==pred;qr+=1
 return dict(two_ratio_laws=laws,physical_sites=sites,fill_records=fills,positive_public_coefficients=positive,negative_public_coefficients=negative,minimum_abs_coefficient=minimum,maximum_abs_coefficient=maxnum,single_ratio_walsh_checks=walsh,semiprime_QR_checks=qr)
if __name__=='__main__':print(json.dumps(run(),indent=2,sort_keys=True))
