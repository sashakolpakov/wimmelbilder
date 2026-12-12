"""Exact two physical row bins on nC at any prescribed v. C>=n must preserve the least prime."""
from fractions import Fraction as F
from itertools import product
from math import gcd,isqrt
from random import SystemRandom


def carrier(C,offset=0):
    # Round C(sqrt(5)-1)/4 exactly. The radical is irrational.
    return (isqrt(5*C*C)-C+2)//4+offset


def ceildiv(a,b):
    return -((-a)//b)


def intervals_at_shift(m,lower,upper,shift):
    start=(lower-shift)%m
    length=upper-lower
    if start+length<=m:
        return [(start,start+length)]
    return [(start,m),(0,start+length-m)]


def exact_cdf(n,C,k,c,v,first,second,p):
    q,s=n//p,(p-1)//2
    m=n*C
    step=p*C
    cases=list(product(zip(first,first[1:]),zip(second,second[1:])))
    counts=[0]*len(cases)
    for w in range(1-s,s-1):
        mult=min(s-1,s-2-w)-max(0,-w)+1
        initial=(k*(p*v+2*w))%step
        shift=(n*c*(p*v+2*w))%m
        for index,((a,b),(u,z)) in enumerate(cases):
            for l,r in intervals_at_shift(m,u,z,shift):
                lo,hi=max(a,l),min(b,r)
                if lo<hi:
                    counts[index]+=mult*(ceildiv(hi-initial,step)-ceildiv(lo-initial,step))
    assert sum(counts)==q*s*(s-1)
    total=0
    out=[]
    for count in counts[:-1]:
        total+=count
        out.append(F(total,q*s*(s-1)))
    return out


def sample(n,C,k,v,first,second,*,offset=0,rng=None):
    """Return two bins and the original ticket for auditing. No native factors as inputs."""
    if n<25 or gcd(n,6)!=1 or C<n or not 0<=v<C or gcd(k,n)!=1:
        raise ValueError("requires an admissible composite, preserving pad, unit row and attainable v")
    m=n*C
    for cuts in (first,second):
        if not cuts or cuts[0]!=0 or cuts[-1]!=m or any(a>=b for a,b in zip(cuts,cuts[1:])):
            raise ValueError("invalid physical cuts")
    rng=rng or SystemRandom()
    widths=[(b-a)*(z-u) for a,b in zip(first,first[1:]) for u,z in zip(second,second[1:])]
    accum=0
    public=[]
    for width in widths[:-1]:
        accum+=width
        public.append(F(accum,m*m))
    bits=n.bit_length()+len(widths).bit_length()+8
    prefix=rng.getrandbits(bits)
    ncols=len(second)-1
    c=carrier(C,offset)
    divisions=0
    def finish(index,path):
        return divmod(index,ncols),dict(bits=bits,prefix=prefix,divisions=divisions,path=path)
    if not public:
        return finish(0,'constant')
    lo,hi=F(prefix,1<<bits),F(prefix+1,1<<bits)
    gap=min(max(lo-z,z-hi,F(0)) for z in public)
    idx=sum(z<=lo for z in public)
    previous,height=4,4
    while True:
        stop=min(height,isqrt(n))
        for d in range(previous+1,stop+1):
            divisions+=1
            if n%d==0:
                actual=exact_cdf(n,C,k,c,v,first,second,d)
                while True:
                    li=sum(z<=lo for z in actual)
                    if li==sum(z<=hi for z in actual):
                        return finish(li,'repair')
                    prefix=2*prefix+rng.getrandbits(1)
                    bits+=1
                    lo,hi=F(prefix,1<<bits),F(prefix+1,1<<bits)
        if stop==isqrt(n):
            raise ValueError("input must be composite")
        # Two lexicographic rectangle pieces. Fibonacci-block discrepancy decreases
        # as log(R)/R; the perturbation is bounded uniformly by sqrt(n)/C.
        bound=F(180*(height.bit_length()+1),height)+F(3*(2*abs(offset)+1)*(isqrt(n)+1),C)
        if gap>bound:
            return finish(idx,'public')
        previous,height=stop,2*height


def adaptive_carrier(C,v):
    H=isqrt(C-1)+1
    num,den=v,C
    older,previous=1,0
    chosen=1
    while den:
        a,rem=divmod(num,den)
        current=a*previous+older
        if current>H:
            break
        chosen=current
        older,previous=previous,current
        num,den=den,rem
    return chosen


def adaptive_sample(n,C,k,v,first,second,*,rng=None,on_repair=None):
    """Pair with an address-dependent carrier; reports its value and the two labels."""
    if n<25 or gcd(n,6)!=1 or C<n or not 0<=v<C or gcd(k,n)!=1:
        raise ValueError("invalid native or pad")
    m=n*C
    for cuts in (first,second):
        if not cuts or cuts[0]!=0 or cuts[-1]!=m or any(a>=b for a,b in zip(cuts,cuts[1:])):
            raise ValueError("invalid cuts")
    rng=rng or SystemRandom()
    c=adaptive_carrier(C,v)
    rem=c*v%C
    signed=min(rem,C-rem)
    S=isqrt(n)
    guard=F(1,S)+F((S+1)*(c+signed),C)
    bits=2*n.bit_length()+(len(first)+len(second)).bit_length()+8
    prefix=rng.getrandbits(bits)
    lo,hi=F(prefix,1<<bits),F(prefix+1,1<<bits)
    def bin_at(x,cuts):
        return sum(F(b,m)<=x for b in cuts[1:-1])
    boundaries=set(first)|set(second)
    if all(max(lo-F(b,m),F(b,m)-hi,F(0))>guard for b in boundaries):
        return c,(bin_at(lo,first),bin_at(lo,second)),(lo,False,None)
    if on_repair is not None:
        on_repair()
    p=next(d for d in range(5,S+1) if n%d==0)
    q=n//p
    s=(p-1)//2
    w=rng.randrange(s-1)-rng.randrange(s)
    while lo*q//1!=ceildiv((hi*q).numerator,(hi*q).denominator)-1:
        prefix=2*prefix+rng.getrandbits(1)
        bits+=1
        lo,hi=F(prefix,1<<bits),F(prefix+1,1<<bits)
    start=(k*(p*v+2*w))%(p*C)
    base=F(int(q*lo)*p*C+start,m)
    dbase=F(c*(p*v+2*w),C)
    return c,(bin_at(base,first),bin_at((base+dbase)%1,second)),(lo,True,w)
