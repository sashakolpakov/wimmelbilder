#!/usr/bin/env python3
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import gcd
import json
from quick import evalq,eval_pair,chi

def trim(a):
 while a and a[-1]==0:a.pop()
 return a

def add(a,b):return trim([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])
def scale(k,a):return trim([k*x for x in a])
def sub(a,b):return add(a,scale(-1,b))
def mul(a,b):
 out=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):out[i+j]+=x*y
 return trim(out)
def power(a,k):
 out=[1]
 for _ in range(k):out=mul(out,a)
 return out

def symbolic(n,A,B):
 f=[B,A,0,1];G=scale(16,power(f,2))
 base={0:[],1:[1],2:[1],3:[-A*A,12*B,6*A,0,3],4:scale(2,[-8*B*B-A**3,-4*A*B,-5*A*A,20*B,5*A,0,1])}
 @lru_cache(None)
 def P(k):
  if k in base:return base[k]
  m=k//2
  if k%2:
   left=mul(P(m+2),power(P(m),3));right=mul(P(m-1),power(P(m+1),3))
   return sub(mul(G,left),right) if m%2==0 else sub(left,mul(G,right))
  return mul(P(m),sub(mul(P(m+2),power(P(m-1),2)),mul(P(m-2),power(P(m+1),2))))
 return P(n)

def evaluate(c,x):
 out=0
 for a in reversed(c):out=out*x+a
 return out

symbolic_count=0
for n in (3,5,7,9,11):
 for A,B in ((0,1),(1,1),(-1,0)):
  c=symbolic(n,A,B);d=[i*c[i] for i in range(1,len(c))]
  assert all(v%n==0 for v in d)
  Q=[v//n for v in d]
  for x in (-2,0,1,3):
   a,b=evalq(n,A,B,x)
   assert a==evaluate(c,x)%(n*n) and b==evaluate(Q,x)%n
   symbolic_count+=1

cohorts=[];lifts=0
for p in (5,7,11,13):
 stats={name:Counter() for name in ('ordinary','supersingular')}
 witnesses=[]
 for A in range(p):
  for B in range(p):
   if (4*A**3+27*B*B)%p==0:continue
   t=-sum(chi(x**3+A*x+B,p) for x in range(p))
   typ='supersingular' if t==0 else 'ordinary';s=stats[typ];s['curves']+=1
   for x in range(p):
    v,Q=evalq(p,A,B,x);weights=1+chi(x**3+A*x+B,p)
    s['all_x']+=1;s['zero_Q_all_x']+=int(Q==0)
    s['affine_points']+=weights;s['zero_Q_affine_points']+=weights*int(Q==0)
    for da,db,dx in ((p,0,0),(0,p,0),(0,0,p)):
     assert evalq(p,A+da,B+db,x+dx)[1]==Q;lifts+=1
    if typ=='supersingular' and Q and weights and not witnesses:
     witnesses.append({'A':A,'B':B,'x':x,'Q':Q,'trace':t})
 cohorts.append({'p':p,'counts':{key:dict(v) for key,v in stats.items()},'supersingular_nonzero_at_actual_point':witnesses})

composites=[];native_checks=0
for n,ps in ((35,(5,7)),(55,(5,11)),(77,(7,11)),(143,(11,13))):
 for A,B in ((0,1),(1,1),(-1,0),(2,3)):
  gd=gcd(4*A**3+27*B*B,n)
  if gd!=1:
   composites.append({'n':n,'A':A,'B':B,'excluded_singular_discriminant_gcd':gd});continue
  census=Counter();native_types={str(p):(-sum(chi(x**3+A*x+B,p) for x in range(p))==0) for p in ps}
  for x in range(n):
   v,Q=evalq(n,A,B,x);census[str(gcd(Q,n))]+=1
   for p in ps:
    vp,dp=eval_pair(n,A,B,x,p*p);assert dp%p==0
    local=(dp//p)*pow(n//p,-1,p)%p
    assert local==Q%p
    assert evalq(n,A+p,B,x)[1]%p==Q%p
    native_checks+=1
  composites.append({'n':n,'A':A,'B':B,'supersingular_native':native_types,'raw_x_gcd_counts':dict(sorted(census.items()))})

power_checks=0
for n in (25,49):
 for A,B in ((0,1),(1,1),(-1,0)):
  if gcd(4*A**3+27*B*B,n)!=1:continue
  for x in range(n):evalq(n,A,B,x);power_checks+=1

# Independent characteristic-zero additive-slope check at (3,5) on y²=x³−2.
P=(Fraction(3),Fraction(5));R=P;Badd=Fraction(0);rational=[]
for k in range(2,12):
 if R==P:slope=3*P[0]**2/(2*P[1])
 else:slope=(R[1]-P[1])/(R[0]-P[0])
 xn=slope*slope-R[0]-P[0];yn=-R[1]+slope*(R[0]-xn)
 R=(xn,yn);Badd+=slope
 if k%2:
  c=symbolic(k,0,-2);der=[i*c[i] for i in range(1,len(c))]
  expected=2*P[1]*evaluate(der,P[0])/(k*evaluate(c,P[0]))
  assert Badd==expected
  rational.append({'n':k,'additive_coordinate':str(Badd)})

print(json.dumps({'scope':'Exact binary EDS quotient evaluations; factors and traces only grade outputs.',
 'prime_cohorts':cohorts,'composite_cohorts':composites,'rational_additive_identity':rational,
 'totals':{'symbolic_dual_comparisons':symbolic_count,'prime_lift_invariance_checks':lifts,
 'composite_native_comparisons':native_checks,'separate_prime_power_evaluations':power_checks},'status':'PASS'},sort_keys=True,indent=2))
