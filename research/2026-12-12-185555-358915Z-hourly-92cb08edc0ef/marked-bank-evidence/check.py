from math import gcd,isqrt
from itertools import product
from fractions import Fraction
import json

def jac(a,n):
 a%=n;s=1
 while a:
  while a%2==0:
   a//=2
   if n%8 in (3,5):s=-s
  a,n=n,a
  if a%4==n%4==3:s=-s
  a%=n
 return s if n==1 else 0

def least(n):
 return next((p for p in range(3,isqrt(n)+1,2) if n%p==0),n)

def fields():
 arms=us=sites=fills=0; signs=set(); min_delta=None
 for n in (15,25,45,77,1009*1013):
  p=least(n);q=n//p
  for ell in (7,11,19,23,31):
   if n%ell==0:continue
   arms+=1;delta=jac(p,ell);signs.add(delta)
   for u in range(1,ell):
    if jac(u,ell)!=-jac(n,ell):continue
    us+=1;total=0;hist={}
    for a in range(1,ell):
     y=a*pow(p,-1,ell)%ell;mark=jac(a,ell)
     assert mark==delta*jac(y,ell)
     raw=[]
     for R in (1,4):
      t=u*a*a*R%ell
      assert jac(t,ell)==-jac(n,ell)
      f=jac((a+p)*(a+t*q),ell)
      assert f==jac(y*(1+y)*(1+n*u*R*y),ell)
      raw.append(f)
     for coins in product((-1,1),repeat=4):
      row=[raw[i//2] if raw[i//2] else coins[i] for i in range(4)]
      total+=mark*(1-row[0]*row[1])*row[2]*row[3]
      hist[mark,row[0]]=hist.get((mark,row[0]),0)+1
      fills+=1
     sites+=1
    assert total==16*delta
    for b in (-1,1):
     assert hist.get((1,b),0)==hist.get((-1,b),0)
 return dict(native_arm_pairs=arms,conditioned_u_laws=us,physical_sites=sites,fill_records=fills,orientations=sorted(signs),four_bit_mean='delta/(ell-1)',single_mark_independent=True)

def composite():
 out=[]
 for n in (15,25,27,35,45,77,105):
  p=least(n);q=n//p;D=4*n-1
  assert jac(p,D)==1
  u=next(a for a in range(1,D) if gcd(a,D)==1 and jac(a,D)==-1)
  c=next(a for a in range(2,D) if gcd(a,D)==1)
  count=zeros=0
  for a in range(1,D):
   if gcd(a,D)!=1:continue
   y=a*pow(p,-1,D)%D
   assert jac(a,D)==jac(y,D) and jac(c*a,D)==jac(c*y,D)
   for R in (1,c*c%D):
    t=u*a*a*R%D
    assert jac(t,D)==-jac(n,D)
    physical=jac((a+p)*(a+t*q),D)
    proxy=jac(y*(1+y)*(1+n*u*R*y),D)
    assert physical==proxy
    zeros+=int(physical==0)
   count+=1
  out.append(dict(n=n,D=D,u=u,c=c,unit_sites=count,raw_zero_slots=zeros,least_prime_character=jac(p,D)))
 return out

if __name__=='__main__':
 print(json.dumps(dict(prime_fields=fields(),composite_arms=composite()),indent=2,sort_keys=True))
