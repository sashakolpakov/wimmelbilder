"""Finite exact tests for the two fixed quadratic orders. Uses the standard library."""
import json
from math import gcd


class Order:
    # basis (1,w) with w*w = linear*w + constant
    def __init__(self, linear, constant):
        self.linear=linear
        self.constant=constant

    def multiply(self, x, y, modulus=None):
        a,b=x
        c,d=y
        z=(a*c+self.constant*b*d, a*d+b*c+self.linear*b*d)
        return z if modulus is None else tuple(t%modulus for t in z)

    def conj(self,x):
        a,b=x
        return (a+self.linear*b,-b)

    def norm(self,x):
        return self.multiply(x,self.conj(x))[0]

    def power(self,x,n,modulus=None):
        out=(1,0)
        while n:
            if n&1:out=self.multiply(out,x,modulus)
            x=self.multiply(x,x,modulus)
            n//=2
        return out

    def euclidean_gcd(self,x,y):
        while y!=(0,0):
            den=self.norm(y)
            nums=self.multiply(x,self.conj(y))
            q=tuple((2*v+den)//(2*den) for v in nums)
            qy=self.multiply(q,y)
            z=tuple(a-b for a,b in zip(x,qy))
            assert abs(self.norm(z))<abs(den)
            x,y=y,z
        return x


D2=Order(0,2)
D5=Order(1,1)


def correction(order, alpha, eps, moduli, periods):
    j=0
    step=1
    for mod,period in zip(moduli,periods):
        eligible=[j+t*step for t in range(period//step)
                  if order.multiply(alpha,order.power(eps,j+t*step,mod),mod)[1]==0]
        assert len(eligible)==1
        j,step=eligible[0],period
    return j


def solve(N,s,D,h):
    assert gcd(N,2*D)==1 and s*s%N==D%N
    if D==2:
        ring,eps=D2,(1,1)
        alpha=ring.euclidean_gcd((N,0),(s,1))
        f=3**h
        mods=[3**i for i in range(1,h+1)]
        orders=[4*3**(i-1) for i in range(1,h+1)]
        assert gcd(N,3)==1
    else:
        ring,eps=D5,(0,1)
        w=(1-s)*pow(2,-1,N)%N
        alpha=ring.euclidean_gcd((N,0),(-w,1))
        f=2**h
        mods=[2**i for i in range(3,h+2)]
        orders=[3*2**(i-2) for i in range(3,h+2)]
    assert abs(ring.norm(alpha))==N
    multiplier=5 if D==5 and N%8 in (3,5) else 1
    if multiplier==5:alpha=ring.multiply(alpha,(-1,2))
    j=correction(ring,alpha,eps,mods,orders)
    a,b=ring.multiply(alpha,ring.power(eps,j))
    if D==2:
        assert b%f==0
        m,n=a,b//f
    else:
        assert b%(2*f)==0
        m,n=a+b//2,b//(2*f)
    assert gcd(m,n)==1 and abs(m*m-D*(f*n)**2)==multiplier*N
    assert gcd(n,N)==1 and m*pow(n,-1,N)%N==f*s%N
    return multiplier


def census():
    cases=[(2,[7*17,17*23,7**2*17,7*17**2],range(1,5)),
           (5,[11*19,11*41,19*29,29*31,11**2*41,19*29**2],range(3,8))]
    rows=[]
    for D,moduli,hs in cases:
        for N in moduli:
            roots=[s for s in range(N) if s*s%N==D]
            assert len(roots)==4
            markers={solve(N,s,D,h) for s in roots for h in hs}
            assert len(markers)==1
            rows.append(dict(D=D,N=N,roots=len(roots),conductor_exponents=list(hs),minimum_multiplier=markers.pop()))
    longrows=[]
    for h in (1,4,7):
        f=3**h;N=f*f-2
        j=correction(D2,(f,1),(1,1),[3**i for i in range(1,h+1)],[4*3**(i-1) for i in range(1,h+1)])
        assert j==2*f//3 and N%7==0
        a,b=D2.multiply((f,1),D2.power((1,1),j))
        assert b%f==0 and a*a-2*b*b==N
        longrows.append(dict(h=h,N=N,least_absolute_exponent=j,
                             bits_in_positive_exponent_witness=max(a.bit_length(),(b//f).bit_length())))
    return dict(contractor_cases=sum(r['roots']*len(r['conductor_exponents']) for r in rows),
                checks=rows,long_orbit_checks=longrows)


if __name__=='__main__':
    print(json.dumps(census(),indent=2))
