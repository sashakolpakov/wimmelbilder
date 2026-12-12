from functools import lru_cache
from math import gcd

def eval_pair(n,A,B,x,M):
 def add(a,b):return ((a[0]+b[0])%M,(a[1]+b[1])%M)
 def neg(a):return (-a[0]%M,-a[1]%M)
 def sub(a,b):return add(a,neg(b))
 def mul(a,b):return (a[0]*b[0]%M,(a[0]*b[1]+a[1]*b[0])%M)
 def scale(k,a):return (k*a[0]%M,k*a[1]%M)
 def power(a,k):
  out=(1,0)
  while k:
   if k&1:out=mul(out,a)
   a=mul(a,a);k>>=1
  return out
 X=(x%M,1);F=add(add(power(X,3),scale(A,X)),(B%M,0));G=scale(16,power(F,2))
 p3=sub(add(add(scale(3,power(X,4)),scale(6*A,power(X,2))),scale(12*B,X)),(A*A%M,0))
 p4=scale(2,sub(sub(sub(add(add(power(X,6),scale(5*A,power(X,4))),scale(20*B,power(X,3))),scale(5*A*A,power(X,2))),scale(4*A*B,X)),((8*B*B+A**3)%M,0)))
 base={0:(0,0),1:(1,0),2:(1,0),3:p3,4:p4}
 @lru_cache(None)
 def P(k):
  if k in base:return base[k]
  m=k//2
  if k%2:
   left=mul(P(m+2),power(P(m),3));right=mul(P(m-1),power(P(m+1),3))
   return sub(mul(G,left),right) if m%2==0 else sub(left,mul(G,right))
  return mul(P(m),sub(mul(P(m+2),power(P(m-1),2)),mul(P(m-2),power(P(m+1),2))))
 return P(n)

def evalq(n,A,B,x):
 val,der=eval_pair(n,A,B,x,n*n)
 assert der%n==0,(n,A,B,x,val,der)
 return val,der//n

def chi(x,p):return 0 if x%p==0 else (1 if pow(x%p,(p-1)//2,p)==1 else -1)
if __name__=='__main__':
 for p,A,B in [(5,0,1),(5,1,1),(7,1,0),(7,-1,0),(11,-1,0),(13,-1,0)]:
  trace=-sum(chi(x**3+A*x+B,p) for x in range(p))
  print(p,A,B,'trace',trace,'qvalues',[evalq(p,A,B,x)[1] for x in range(p)])
