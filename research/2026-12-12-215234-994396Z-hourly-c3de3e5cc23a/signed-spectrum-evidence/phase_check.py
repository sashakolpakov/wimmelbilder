"""Certified quadratic phase, proper-divisor verification, and physical matrix controls."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import gcd,isqrt
import json


def atan_small(x,bits):
    eps=F(1,1<<bits)
    if x<0:
        a,b=atan_small(-x,bits)
        return -b,-a
    term=x
    total=F(0)
    sign=1
    k=0
    while True:
        total+=sign*term/(2*k+1)
        term*=x*x
        k+=1
        sign=-sign
        rem=sign*term/(2*k+1)
        if abs(rem)<=eps:
            return min(total,total+rem),max(total,total+rem)


@lru_cache(None)
def pi_range(bits):
    a,b=atan_small(F(1,5),bits+6)
    c,d=atan_small(F(1,239),bits+6)
    return 16*a-4*d,16*b-4*c


def atan_ratio(x,bits):
    pl,ph=pi_range(bits+5)
    if x>1:
        a,b=atan_ratio(1/x,bits+1)
        return pl/2-b,ph/2-a
    if x>F(1,2):
        a,b=atan_small((x-1)/(x+1),bits)
        return pl/4+a,ph/4+b
    return atan_small(x,bits)


def angle(T,D,n):
    bits=2*n.bit_length()+20
    scale=1<<bits
    disc=4*D-T*T
    if disc<=0 or T==0:
        raise ValueError("nonreal nonvertical pair required")
    root=isqrt(disc*scale*scale)
    left=F(root,scale*abs(T))
    right=F(root+int(root*root!=disc*scale*scale),scale*abs(T))
    a,_=atan_ratio(left,bits)
    _,b=atan_ratio(right,bits)
    pl,ph=pi_range(bits+5)
    lo,hi=a/ph,b/pl
    if T<0:
        lo,hi=1-hi,1-lo
    assert hi-lo<F(1,128*n*n)
    return lo,hi


def convergent_denominators(x,limit):
    a,b=x.numerator,x.denominator
    older,current=1,0
    while b:
        j,r=divmod(a,b)
        a,b=b,r
        older,current=current,j*current+older
        if current>limit:
            break
        yield current


def phase_read(n,T,D,B):
    if T==0:
        return "constant",0
    if D==1:
        g=gcd(6,n)
        if 1<g<n:
            return "guard",g
        return "constant",T
    H=2+D+abs(T)
    width=2*(128*(H+1)*n*n*(B+2)).bit_length()+4
    s=isqrt(n)
    for t in range(s,max(1,s-width)-1,-1):
        if t>1 and n%t==0:
            return "close",t
    a,b=angle(T,D,n)
    for Q in convergent_denominators((a+b)/2,2*n):
        g=gcd(Q,n)
        if 1<g<n:
            return "continued fraction",g
    return "unverified",None


def trace(T,D,k):
    a,b=2,T
    for _ in range(k):
        a,b=b,T*b-D*a
    return a


def companion(row):
    d=len(row)
    return [[int(i==j+1) if j<d-1 else -row[i]
             for j in range(d)] for i in range(d)]


def physical_traces(row,stop):
    a=companion(row)
    d=len(a)
    b=[[int(i==j) for j in range(d)] for i in range(d)]
    out=[d]
    for _ in range(stop):
        b=[[sum(b[i][r]*a[r][j] for r in range(d)) for j in range(d)] for i in range(d)]
        out.append(sum(b[i][i] for i in range(d)))
    return out


def cycle_trace(k,size,mod=None):
    step=[0]*size
    step[1]=step[-1]=1
    vec=[1]+[0]*(size-1)
    def multiply(a,b):
        v=[0]*size
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                v[(i+j)%size]+=x*y
        return [t%mod for t in v] if mod else v
    while k:
        if k&1:
            vec=multiply(vec,step)
        k//=2
        if k:
            step=multiply(step,step)
    return (size*vec[0])%mod if mod else size*vec[0]


def make_large(n,p,q):
    # tan(x)=sin(x)/cos(x) at x=pi/(2q), rigorously rounded after a few series terms.
    precision=720
    pl,ph=pi_range(precision)
    x0,x1=pl/(2*q),ph/(2*q)
    def trig(x,start):
        term=x if start else F(1)
        total=term
        degree=start
        while True:
            term*=-x*x/((degree+1)*(degree+2))
            if abs(term)<F(1,1<<precision):
                return min(total,total+term),max(total,total+term)
            total+=term
            degree+=2
    sl,_=trig(x0,1)
    _,su=trig(x1,1)
    cl,_=trig(x1,0)
    _,cu=trig(x0,0)
    u=2**600
    vl,vu=round(u*sl/cu),round(u*su/cl)
    assert vl==vu
    v=vl
    lo,hi=angle(2*u,u*u+v*v,n)
    target=F(1,2*q)
    assert max(abs(target-lo),abs(target-hi))<F(1,16*n*n)
    method,g=phase_read(n,2*u,u*u+v*v,1)
    assert method=="continued fraction" and g==q and n//g==p
    return dict(n_bits=n.bit_length(),u_bits=u.bit_length(),v=str(v),
                verified_divisor=str(g),method=method,absolute_small_trace_promised=False)


def main():
    c=Counter()
    witness=None
    primes=(5,7,11,13,17,19,23,29,31)
    for p,q in combinations(primes,2):
        n=p*q
        for D in range(1,13):
            for T in range(-isqrt(4*D),isqrt(4*D)+1):
                if T*T>=4*D:
                    continue
                c["quadratic pairs"]+=1
                S=trace(T,D,p)+trace(T,D,q)
                if 2*abs(S)>=n:
                    continue
                c['truthful centered small lifts']+=1
                method,value=phase_read(n,T,D,abs(S))
                if method=='constant':
                    assert S==2*value
                else:
                    assert value in (p,q)
                c[method]+=1
                torsion=F(T*T,D)-2 in (-2,-1,0,1,2)
                if not torsion:
                    c["nontorsion truthful lifts"]+=1
                    if witness is None and S!=2*T:
                        witness=dict(n=n,p=p,q=q,trace=T,det=D,observed_integer=S,
                                     modular_reading=(trace(T,D,n)+T)%n)
                if T:
                    lo,hi=angle(T,D,n)
                    assert 0<lo<hi<1
                    c["small certified angles"]+=1
    p,q=2**61-1,2**89-1
    large=make_large(p*q,p,q)
    polys={3:[1,1],4:[1,0],6:[1,-1],8:[1,0,0,0]}
    for h,phi in polys.items():
        for scale in (1,2,3):
            deg=len(phi)
            for row,is_full in [
                ([a*scale**(deg-i) for i,a in enumerate(phi)],False),
                ([-scale**h]+[0]*(h-1),True)]:
                vals=physical_traces(row,6*h)
                for t in range(1,h+1):
                    if gcd(t,h)!=1:
                        continue
                    for j in range(6):
                        k=t+h*j
                        expected=0 if is_full else {3:-1,4:0,6:1,8:0}[h]*scale**k
                        assert vals[k]==expected
                        c["positive-power class checks"]+=1
    n=101*103
    actual=[cycle_trace(x,103) for x in (101,103)]
    raw=(cycle_trace(n,103,n)+cycle_trace(1,103,n))%n
    assert actual==[0,206] and raw==206 and gcd(raw,n)==103
    return dict(counts=c,small_nontorsion_example=witness,large_planted_phase=large,
                truthful_cycle=dict(n=n,dimension=103,prime_traces=actual,reading=raw,factor=gcd(raw,n)))

if __name__=="__main__":
    print(json.dumps(main(),indent=2,sort_keys=True))
