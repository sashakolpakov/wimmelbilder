"""Additional public-ring trace; no native factors or roots enter the computation."""
from math import gcd
import json
from algebra import Algebra,FactorFound,inverse,mv
from check_algebra import scalar


class Exceptional(Exception):pass


class RingCurve:
    def __init__(self,A):self.A=A;self.n=A.n;self.a=self.const(-1156)
    def const(self,c):return [(c*x)%self.n for x in self.A.identity]
    def addv(self,a,b):return [(x+y)%self.n for x,y in zip(a,b)]
    def sub(self,a,b):return [(x-y)%self.n for x,y in zip(a,b)]
    def mul(self,a,b):return self.A.mul(a,b)
    def inv(self,a):
        matrix=self.A.multiplication_matrix(a)
        try:inv=inverse(matrix,self.n)
        except AssertionError:raise Exceptional('singular multiplication matrix')
        b=mv(inv,self.A.identity,self.n);assert self.mul(a,b)==self.A.identity
        return b
    def div(self,a,b):return self.mul(a,self.inv(b))
    def point(self,x,y):return self.const(x),self.const(y)
    def plus(self,P,Q):
        if P is None:return Q
        if Q is None:return P
        x,y=P;u,v=Q;zero=[0]*self.A.d
        if x==u:
            if self.addv(y,v)==zero:return None
            if y!=v:raise Exceptional('equal x with mixed y equality')
            num=self.addv(self.mul(self.const(3),self.mul(x,x)),self.a)
            den=self.mul(self.const(2),y)
        else:num=self.sub(v,y);den=self.sub(u,x)
        slope=self.div(num,den)
        z=self.sub(self.sub(self.mul(slope,slope),x),u)
        out=z,self.sub(self.mul(slope,self.sub(x,z)),y)
        assert self.mul(out[1],out[1])==self.addv(self.mul(self.mul(out[0],out[0]),out[0]),self.mul(self.a,out[0]))
        return out
    def times(self,P,k):
        out=None
        for bit in bin(k)[2:]:
            out=self.plus(out,out)
            if bit=='1':out=self.plus(out,P)
        return out


def control():
    n=4661;A=Algebra.multiquadratic(n,[2564,2774]);E=RingCurve(A)
    Q1=(E.const(1208),[0,1,0,0]);Q2=(E.const(2754),[0,0,1,0])
    try:V1=E.times(Q1,10);V2=E.times(Q2,10)
    except FactorFound as e:return dict(status='early-verified-factor',factor=e.factor)
    except Exceptional as e:return dict(status='early-exception',detail=str(e))
    assert V1 is not None and V2 is not None
    if V1[0]!=V2[0]:return dict(status='unequal-x',x1=V1[0],x2=V2[0])
    h=E.sub(V1[1],V2[1]);C,first=A.split(h,'kernel')
    assert C is not None and C.d==2
    P=E.point(-16,120);Q=E.point(-2,48);attempts=[];chosen=None
    for lam in (2,4,6):
        try:
            R=E.plus(P,E.times(Q,lam));V=E.times(R,10)
            if V is None:attempts.append(dict(lam=lam,status='infinity'));continue
            # This ordinary point must have scalar coordinates in the original basis.
            assert all(x==0 for x in V[0][1:]+V[1][1:])
            g=gcd(V[1][0],n)
            if g!=1:
                attempts.append(dict(lam=lam,status='nonunit-y',gcd=g));continue
            if V[0]!=V1[0]:attempts.append(dict(lam=lam,status='different-x',x=V[0][0]));continue
            attempts.append(dict(lam=lam,status='matched-unit-point',x=V[0][0],y=V[1][0]))
            chosen=V;break
        except FactorFound as e:attempts.append(dict(lam=lam,status='verified-factor',factor=e.factor))
        except Exceptional as e:attempts.append(dict(lam=lam,status='exception',detail=str(e)))
    if chosen is None:return dict(status='one-descent-only',first=first,attempts=attempts)
    h2=E.sub(V1[1],chosen[1]);B,second=C.split(C.project_global(h2),'kernel')
    assert B is not None and B.d==1
    t=scalar(B,[0,1,0,0]);u=scalar(B,[0,0,1,0])
    assert t*t%n==2564 and u*u%n==2774
    return dict(status='two-public-orbit-descents',x10=V1[0],y10Q1=V1[1],y10Q2=V2[1],
          first_difference=h,first=first,attempts=attempts,second_difference=h2,second=second,
          recovered_roots=(t,u),root_congruences_verified=True,
          scope='Tiny exact trace; no general cheap encounter guarantee')


if __name__=='__main__':print(json.dumps(control(),sort_keys=True,indent=2))
