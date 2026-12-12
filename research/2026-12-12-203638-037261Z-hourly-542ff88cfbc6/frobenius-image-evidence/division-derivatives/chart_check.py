#!/usr/bin/env python3
from fractions import Fraction
import json
from quick import eval_pair

CURVES=((0,1),(1,1),(-1,0))
def add(E,F,p,A):
 P,z=E;Q,w=F
 if P is None:return (Q,(z+w)%p)
 if Q is None:return (P,(z+w)%p)
 x,y=P;u,v=Q
 if x==u and (y+v)%p==0:return (None,(z+w)%p)
 slope=((3*x*x+A)*pow(2*y,-1,p))%p if P==Q else ((v-y)*pow(u-x,-1,p))%p
 xx=(slope*slope-x-u)%p;yy=(-y+slope*(x-xx))%p
 return ((xx,yy),(z+w+slope)%p)

def phi_pair(n,A,B,x,M):
 def mul(a,b):return (a[0]*b[0]%M,(a[0]*b[1]+a[1]*b[0])%M)
 def sub(a,b):return ((a[0]-b[0])%M,(a[1]-b[1])%M)
 X=(x%M,1);F=((x**3+A*x+B)%M,(3*x*x+A)%M)
 P=eval_pair(n,A,B,x,M);Pm=eval_pair(n-1,A,B,x,M);Pp=eval_pair(n+1,A,B,x,M)
 left=mul(X,mul(P,P));right=mul(F,mul(Pm,Pp))
 return sub(left,(4*right[0]%M,4*right[1]%M))

def local_divided(pair,n,p,pe):
 assert pair[1]%pe==0
 return (pair[1]//pe)*pow(n//pe,-1,p)%p

records=[];assocs=affine=infinity=0
for p in (5,7,11,13):
 for A,B in CURVES:
  if (4*A**3+27*B*B)%p==0:continue
  points=[None]+[(x,y) for x in range(p) for y in range(p) if (y*y-x**3-A*x-B)%p==0]
  for P in points:
   for Q in points:
    for R in points:
     assert add(add((P,0),(Q,0),p,A),(R,0),p,A)==add((P,0),add((Q,0),(R,0),p,A),p,A)
     assocs+=1
  local_affine=local_infinity=0
  for P in points[1:]:
   E=(None,0)
   for n in range(1,32):
    E=add(E,(P,0),p,A)
    if n%2==0:continue
    pe=1;temp=n
    while temp%p==0:pe*=p;temp//=p
    M=pe*p;x,y=P
    psi=eval_pair(n,A,B,x,M);phi=phi_pair(n,A,B,x,M)
    qpsi=local_divided(psi,n,p,pe);qphi=local_divided(phi,n,p,pe)
    if E[0] is None:
     assert psi[0]%p==0 and phi[0]%p!=0
     assert E[1]==y*qphi*pow(phi[0],-1,p)%p
     infinity+=1;local_infinity+=1
    else:
     assert psi[0]%p!=0
     assert E[1]==2*y*qpsi*pow(psi[0],-1,p)%p
     assert E[0][0]==phi[0]*pow(psi[0],-2,p)%p
     affine+=1;local_affine+=1
  records.append({'p':p,'A':A,'B':B,'base_points':len(points),'affine_grades':local_affine,'infinity_grades':local_infinity})

# Characteristic-zero independent order-three check.
A=-21;B=37;x=Fraction(3);y=Fraction(1)
slope=(3*x*x+A)/(2*y);x2=slope*slope-2*x;y2=-y+slope*(x-x2)
assert (x2,y2)==(x,-y) and slope==3
# φ3 = x ψ3² −4f P2 P4, symbolic dual evaluation with Fractions.
def mul(a,b):return (a[0]*b[0],a[0]*b[1]+a[1]*b[0])
def plus(a,b):return(a[0]+b[0],a[1]+b[1])
def sc(c,a):return(c*a[0],c*a[1])
def pw(a,n):
 r=(Fraction(1),Fraction(0))
 for _ in range(n):r=mul(r,a)
 return r
X=(x,Fraction(1));f=plus(plus(pw(X,3),sc(A,X)),(Fraction(B),Fraction(0)))
psi=plus(plus(plus(sc(3,pw(X,4)),sc(6*A,pw(X,2))),sc(12*B,X)),(Fraction(-A*A),Fraction(0)))
p4=sc(2,plus(plus(plus(plus(plus(pw(X,6),sc(5*A,pw(X,4))),sc(20*B,pw(X,3))),sc(-5*A*A,pw(X,2))),sc(-4*A*B,X)),(Fraction(-8*B*B-A**3),Fraction(0))))
phi=plus(mul(X,mul(psi,psi)),sc(-4,mul(f,p4)))
assert psi[0]==0 and y*phi[1]/(3*phi[0])==3
print(json.dumps({'scope':'Exact finite chart law and divided-derivative evaluation; no factoring rate inferred.',
 'curves':records,'totals':{'base_associativity_triples':assocs,'affine_derivative_grades':affine,'regular_infinity_grades':infinity},
 'rational_order_three':{'A':A,'B':B,'P':['3','1'],'central_coordinate':'3','phi3':str(phi[0]),'phi3_derivative':str(phi[1])},'status':'PASS'},sort_keys=True,indent=2))
