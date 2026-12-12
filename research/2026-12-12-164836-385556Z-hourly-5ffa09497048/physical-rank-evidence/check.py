from collections import defaultdict
from fractions import Fraction as F
from math import gcd
import json


def floor(x):
    return x.numerator // x.denominator


def frac(x):
    return x-floor(x)


def cell(w,s):
    J=w%s
    I=(w+(s-1)*J)//s
    lo=max(F(J,s),F(I,s-1))
    hi=min(F(J+1,s),F(I+1,s-1))
    assert 0<=I<s-1 and 0<=J<s and lo<hi
    assert w==s*I-(s-1)*J
    return I,J,lo,hi


def intervals_circle(a,b):
    assert 0<b-a<=1
    z=floor(a)
    a,b=a-z,b-z
    return [(a,b)] if b<=1 else [(a,F(1)),(F(0),b-1)]


def mass_bins(a,b,K):
    result=[]
    for k in range(K):
        mass=F(0)
        for x,y in intervals_circle(a,b):
            mass+=max(F(0),min(y,F(k+1,K))-max(x,F(k,K)))
        if mass:
            result.append((k,mass/(b-a)))
    assert sum(v for _,v in result)==1
    return result


def union_length(intervals):
    if not intervals:return F(0)
    vals=sorted(intervals)
    total=F(0); a,b=vals[0]
    for c,d in vals[1:]:
        if c>b:total+=b-a;a,b=c,d
        else:b=max(b,d)
    return total+b-a


def collar(c,eps):
    if 2*eps>=1:return [(F(0),F(1))]
    return intervals_circle(c-eps,c+eps)


def run():
    hs=[0,1,-1,2**80+3,-2**129-7]
    out=[]
    for n,C in [(25,11),(35,13),(49,11),(77,13),(125,17)]:
        p=next(d for d in range(5,n+1,2) if n%d==0)
        assert gcd(C,n)==1 and all(C%d for d in range(2,p))
        q,s,m,Q=n//p,(p-1)//2,n*C,n*C//p
        for K in (3,16):
            direct=defaultdict(F); generated=defaultdict(F)
            knots={F(j,2*s*Q) for j in range(2*s*Q+1)}
            knots.update(F(j,2*(s-1)*Q) for j in range(2*(s-1)*Q+1))
            knots.update(F(j,K) for j in range(K+1))
            knots=sorted(knots)
            lift_counts=defaultdict(F)
            for a,b in zip(knots,knots[1:]):
                U=(a+b)/2
                x=Q+floor(2*s*Q*U); y=3*Q+floor(2*(s-1)*Q*U)
                A=(3*x-y)%m; r=A%C; theta=F(A,m)
                W=x+s*(y-x)-m
                u=frac(2*Q*U); I,J,lo,hi=cell(W,s)
                assert lo<=u<hi
                delta=F(I-J,Q)+u/Q-F(2*W,p*Q)
                assert abs(delta)<F(3,m)
                bit=2*U-theta-delta
                assert bit.denominator==1
                bit=int(bit)%2
                assert frac((theta+delta+bit)/2)==U
                labels=tuple(floor(8*frac(theta+F(h*r,C))) for h in hs)
                for h,label in zip(hs,labels):
                    assert label==((8*((1+n*h)*A % m))//m)
                direct[(r,labels,floor(K*U))]+=b-a
                lift_counts[(r,W,floor(q*theta),bit)]+=b-a
            for r in range(C):
                for W in range(1-s,s-1):
                    I,J,lo,hi=cell(W,s)
                    mult=sum(i-j==W for i in range(s-1) for j in range(s))
                    assert hi-lo==F(mult,s*(s-1))
                    v=(pow(p,-1,C)*(r-2*W))%C
                    rho=(p*v+2*W)%(p*C)
                    for j in range(q):
                        theta=F(j,q)+F(rho,p*C*q)
                        assert int(theta*m)%C==r
                        labels=tuple(floor(8*frac(theta+F(h*r,C))) for h in hs)
                        for bit in (0,1):
                            prob=(hi-lo)/C/q/2
                            assert lift_counts[(r,W,j,bit)]==prob
                            base=(theta+F(I-J,Q)-F(2*W,p*Q)+bit)/2
                            ua,ub=base+lo/(2*Q),base+hi/(2*Q)
                            for label,conditional_mass in mass_bins(ua,ub,K):
                                generated[(r,labels,label)]+=prob*conditional_mass
            assert direct==generated and sum(direct.values())==1
            # Public baseline collars include the circular seam, both half-lifts.
            eps_theta=F(1,q); eps_U=F(1,2*q)+F(3,2*m)
            max_union=F(0)
            for r in range(C):
                for bit in (0,1):
                    collars=[]
                    for h in hs:
                        for a in range(8):
                            collars+=collar(frac(F(a,8)-F(h*r,C)),eps_theta)
                    for a in range(K):
                        # U0=(V+bit)/2; wrap preimages are clipped to V in[0,1].
                        for shift in (-1,0,1):
                            center=2*(F(a,K)+shift)-bit
                            left=max(F(0),center-2*eps_U)
                            right=min(F(1),center+2*eps_U)
                            if left<right:collars.append((left,right))
                    mass=union_length(collars)
                    assert mass<=min(F(1),2*8*len(hs)*eps_theta+4*K*eps_U)
                    max_union=max(max_union,mass)
            out.append(dict(n=n,C=C,p=p,rank_bins=K,physical_atoms=len(knots)-1,
                            joint_atoms=len(direct),lift_atoms=len(lift_counts),
                            max_baseline_collar=[max_union.numerator,max_union.denominator]))
    return dict(scope='Exact physical and conditional-lift distributions; no factoring benchmark.',
                carriers=hs,cases=out,physical_atoms=sum(v['physical_atoms'] for v in out),
                joint_atoms=sum(v['joint_atoms'] for v in out),
                lift_atoms=sum(v['lift_atoms'] for v in out))


if __name__=='__main__':print(json.dumps(run(),indent=2,sort_keys=True))
