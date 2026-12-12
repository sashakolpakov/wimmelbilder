"""Native prime orders are used only in grade(); raw extraction uses the composite ring."""
from functools import cache
from math import gcd
from collections import Counter
import json

def evaluations(n,A,B):
    m=n*n
    class Dual:
        __slots__=('a','b')
        def __init__(self,a,b=0):self.a=a%m;self.b=b%m
        def __add__(self,o):
            if not isinstance(o,Dual):o=Dual(o)
            return Dual(self.a+o.a,self.b+o.b)
        __radd__=__add__
        def __neg__(self):return Dual(-self.a,-self.b)
        def __sub__(self,o):return self+-o
        def __rsub__(self,o):return -self+o
        def __mul__(self,o):
            if not isinstance(o,Dual):o=Dual(o)
            return Dual(self.a*o.a,self.a*o.b+self.b*o.a)
        __rmul__=__mul__
        def __pow__(self,k):return Dual(pow(self.a,k,m),k*pow(self.a,k-1,m)*self.b) if k else Dual(1)
    @cache
    def ev(x0):
        x=Dual(x0,1)
        g=x**3+A*x+B
        @cache
        def f(h):
            if h<=2:return Dual(int(h>0))
            if h==3:return 3*x**4+6*A*x*x+12*B*x-A*A
            if h==4:return 2*(x**6+5*A*x**4+20*B*x**3-5*A*A*x*x-4*A*B*x-8*B*B-A**3)
            k=h//2
            if h%2==0:return f(k)*(f(k+2)*f(k-1)**2-f(k-2)*f(k+1)**2)
            l=f(k+2)*f(k)**3;r=f(k-1)*f(k+1)**3
            if k%2:return l-16*g*g*r
            return 16*g*g*l-r
        v=f(n)
        assert v.b%n==0
        return v.a%n,v.b//n
    return ev

def secant(P,T,A,n):
    x,y=P;u,v=T
    if gcd(u-x,n)!=1:return None
    h=(v-y)*pow(u-x,-1,n)%n
    w=(h*h-u-x)%n
    return w,(h*(x-w)-y)%n

def ec_add(P,Q,A,p):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if x==u:
        if (y+v)%p==0:return None
        m=(3*x*x+A)*pow(2*y,-1,p)%p
    else:m=(v-y)*pow(u-x,-1,p)%p
    z=(m*m-x-u)%p
    return z,(m*(x-z)-y)%p

def grade(n,A,B,T,P,S):
    p=next(r for r in range(2,n) if n%r==0);q=n//p
    result=[]
    for r in (p,q):
        def info(Q):
            Q=(Q[0]%r,Q[1]%r)
            V=None;period=None;nQ=None;coQ=None
            for i in range(1,max(3*r,n)+1):
                V=ec_add(V,Q,A,r)
                if V is None and period is None:period=i
                if i==n:nQ=V
                if i==n//r:coQ=V
            return dict(point=Q,order=period,n_multiple=nQ,cofactor_multiple=coQ)
        result.append(dict(field=r,curve_size=1+sum((y*y-x**3-A*x-B)%r==0 for x in range(r) for y in range(r)),
                           T=info(T),P=info(P),S=info(S)))
    return result

def main():
    counts=Counter()
    for n in (55,65,85,95):
        for A in range(9):
            for B in range(9):
                if gcd(4*A**3+27*B**2,n)>1:continue
                counts['smooth curves']+=1
                ev=evaluations(n,A,B)
                points=[(x,y) for x in range(n) for y in range(n)
                        if (y*y-x**3-A*x-B)%n==0 and gcd(2*y,n)==1]
                def status(P):
                    v,b=ev(P[0])
                    return dict(psi=v,scaled_derivative=b,B=2*P[1]*b*pow(v,-1,n)%n)
                for T in points:
                    if ev(T[0])[0]!=0:continue
                    counts['common torsion candidates']+=1
                    for P in points:
                        if gcd(ev(P[0])[0],n)>1:continue
                        S=secant(P,T,A,n)
                        if S is None or gcd(2*S[1]*ev(S[0])[0],n)>1:continue
                        counts['regular comparisons']+=1
                        a,b=status(P),status(S)
                        f=gcd(n,b['B']-a['B'])
                        if f in (1,n):continue
                        counts['proper differential gcds']+=1
                        g=grade(n,A,B,T,P,S)
                        if not g[0]['T']['order']==g[1]['T']['order']==g[0]['field']:continue
                        assert all(h['T']['n_multiple'] is None and h['P']['n_multiple'] is not None
                                   and h['P']['n_multiple']==h['S']['n_multiple'] for h in g)
                        return dict(n=n,coefficients=[A,B],T=T,P=P,P_plus_T=S,results=[a,b],gcd=f,
                                    counters=counts,grade=g)
    raise ValueError('no hit')
if __name__=='__main__':print(json.dumps(main(),indent=2,sort_keys=True))
