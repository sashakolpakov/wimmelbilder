"""A numeric torsion fixture on a public rank-two algebra; plant/grade are separate."""
import json
from functools import cache
from math import gcd

def ring(M,D):
    class Elem:
        __slots__=('a','b')
        def __init__(self,a,b=0): self.a=a%M;self.b=b%M
        def __add__(self,o):
            if not isinstance(o,Elem):o=Elem(o)
            return Elem(self.a+o.a,self.b+o.b)
        __radd__=__add__
        def __neg__(self):return Elem(-self.a,-self.b)
        def __sub__(self,o):return self+(-o)
        def __rsub__(self,o):return o+(-self)
        def __mul__(self,o):
            if not isinstance(o,Elem):o=Elem(o)
            return Elem(self.a*o.a+D*self.b*o.b,self.a*o.b+self.b*o.a)
        __rmul__=__mul__
        def __pow__(self,k):
            assert k>=0
            z=Elem(1);t=self
            while k:
                if k&1:z=z*t
                k//=2
                if k:t=t*t
            return z
        def norm(self):return (self.a*self.a-D*self.b*self.b)%M
        def inv(self):
            v=pow(self.norm(),-1,M)
            return Elem(v*self.a,-v*self.b)
        def coords(self):return [self.a,self.b]
        def __eq__(self,o):
            if not isinstance(o,Elem):o=Elem(o)
            return self.a==o.a and self.b==o.b
    return Elem

def calc(n,A,B,t,T):
    D=t**3+A*t+B
    F=ring(n,D);Lift=ring(n*n,D)
    P=(F(t),F(0,1));T=tuple(F(s) for s in T)
    def on(Q):
        x,y=Q
        return y*y==x**3+A*x+B
    assert on(T) and on(P)
    x,y=P;u,v=T
    m=(v-y)*(u-x).inv()
    s=m*m-x-u;S=(s,m*(x-s)-y);assert on(S)
    def ev(x0):
        X=(Lift(*x0.coords()),Lift(1))
        class Z:
            def __init__(self,a,b=0):self.a=a if isinstance(a,Lift) else Lift(a);self.b=b if isinstance(b,Lift) else Lift(b)
            def __add__(self,o):
                if not isinstance(o,Z):o=Z(o)
                return Z(self.a+o.a,self.b+o.b)
            __radd__=__add__
            def __neg__(self):return Z(-self.a,-self.b)
            def __sub__(self,o):return self+-o
            def __rsub__(self,o):return o+(-self)
            def __mul__(self,o):
                if not isinstance(o,Z):o=Z(o)
                return Z(self.a*o.a,self.a*o.b+self.b*o.a)
            __rmul__=__mul__
            def __pow__(self,k):return Z(self.a**k,k*self.a**(k-1)*self.b) if k else Z(1)
        x=Z(*X);f=x**3+A*x+B
        @cache
        def g(h):
            if h<3:return Z(int(h>0))
            if h==3:return 3*x**4+6*A*x*x+12*B*x-A*A
            if h==4:return 2*(x**6+5*A*x**4+20*B*x**3-5*A*A*x*x-4*A*B*x-8*B*B-A**3)
            k=h//2
            if h%2==0:return g(k)*(g(k+2)*g(k-1)**2-g(k-2)*g(k+1)**2)
            l=g(k+2)*g(k)**3;r=g(k-1)*g(k+1)**3
            return l-16*f*f*r if k%2 else 16*f*f*l-r
        z=g(n);du=z.b.coords();assert all(i%n==0 for i in du)
        return F(*z.a.coords()),F(*(i//n for i in du))
    def status(P):
        psi,der=ev(P[0]);Bv=2*P[1]*der*psi.inv()
        return dict(psi=psi.coords(),norm_psi=psi.norm(),normalized_derivative=der.coords(),B=Bv.coords()),Bv
    assert ev(T[0])[0]==0
    a,u=status(P);b,v=status(S);g=(v-u).coords();fac=gcd(n,*g)
    return dict(n=n,A=A,B=B,t=t,D=D,T=[i.a for i in T],S=[v.coords() for v in S],
                P_value=a,S_value=b,difference=g,verified_gcd=fac)

def plant(p,q):
    def at(r):
        sq={y*y%r:[z for z in range(r) if z*z%r==y*y%r] for y in range(r)}
        for A in range(r):
            for B in range(r):
                if not(4*A**3+27*B**2)%r:continue
                xs=[sq.get((x**3+A*x+B)%r,[]) for x in range(r)]
                if 1+sum(map(len,xs))==p:
                    T=next((x,y) for x,ys in enumerate(xs) for y in ys)
                    return A,B,*T
    def crt(x,y):return x+p*((y-x)*pow(p,-1,q)%q)
    a,b=at(p),at(q)
    A,B,x,y=[crt(j,k) for j,k in zip(a,b)]
    for t in range(101):
        d=t**3+A*t+B
        if all((x-t)%r and pow(d,(r-1)//2,r)==r-1 for r in (p,q)):
            return dict(n=p*q,A=A,B=B,t=t,T=[x,y])

def grade(inputs,p,q):
    n=inputs['n'];A=inputs['A'];B=inputs['B'];t=inputs['t'];T=inputs['T'];d=t**3+A*t+B
    def local(r):
        F=ring(r,d)
        def add(P,Q):
            if P is None:return Q
            if Q is None:return P
            x,y=P;u,v=Q
            if x==u:
                if y+v==0:return None
                sl=(3*x*x+A)*(2*y).inv()
            else:sl=(v-y)*(u-x).inv()
            xx=sl*sl-x-u
            return (xx,sl*(x-xx)-y)
        def mul(k,U):
            V=None
            while k:
                if k&1:V=add(V,U)
                k//=2
                if k:U=add(U,U)
            return V
        def show(P):return [v.coords() for v in P] if P else None
        T0=tuple(F(v) for v in T);P=(F(t),F(0,1));S=add(T0,P)
        assert mul(p,T0) is None and mul(n,P)==mul(n,S) and mul(n,P) is not None
        return dict(field=r,base_order=1+sum((y*y-x**3-A*x-B)%r==0 for x in range(r) for y in range(r)),
                    twist_order=2*(r+1)-p,cofactor_T=show(mul(n//r,T0)),
                    common_n_offset=show(mul(n,P)))
    return [local(p),local(q)]

if __name__=='__main__':
    p,q=101,109;inputs=plant(p,q);result=calc(**inputs)
    graded=grade(inputs,p,q)
    assert result['verified_gcd']==q
    print(json.dumps(dict(public=result,native_grade=graded),indent=2,sort_keys=True))
