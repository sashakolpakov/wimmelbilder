"""Exact two angular signs sharing a hidden divisor-gap integer, with multiplier hidden."""
from fractions import Fraction as Q
from math import gcd, isqrt
from random import SystemRandom


def golden_lag(n):
    return (isqrt(5*n*n)-n+1)//2


def moments(count, mod, a, b):
    """Sums of floor f_i, i*f_i, and f_i^2 for 0<=i<count."""
    stack=[]
    while count:
        a0,a=divmod(a,mod)
        b0,b=divmod(b,mod)
        last=(a*(count-1)+b)//mod
        stack.append((count,a0,b0,last))
        if last==0:
            break
        count,mod,a,b=last,a,mod,mod-b+a-1
    total=weighted=squared=0
    while stack:
        n,A,B,y=stack.pop()
        s1=n*(n-1)//2
        s2=n*(n-1)*(2*n-1)//6
        u=n*y-total
        v=s1*y-(squared-total)//2
        w=n*y*y-2*weighted-total
        total=u+A*s1+B*n
        weighted=v+A*s2+B*s1
        squared=w+A*A*s2+2*A*B*s1+B*B*n+2*A*v+2*B*u
    return total,weighted,squared


def centered_sum(n,h,left,right):
    m=right-left
    b=h*left
    u,v,w=moments(m,n,h,b)
    uu,vv,ww=moments(m,n,h,b+n//2)
    indicators=uu-u
    high_weight=h*(vv-v)+b*indicators-n*((ww-w-indicators)//2)
    total_res=h*m*(m-1)//2+b*m-n*u
    return total_res+n*indicators-2*high_weight


def divisor_table(n):
    """Trial factoring; list (divisor, phi(divisor)) for the rare branch."""
    table=[(1,1)]
    m=n
    p=3
    while p*p<=m:
        old=table[:]
        power=1
        while m%p==0:
            power*=p;m//=p
            table.extend((d*power,v*(power-power//p)) for d,v in old)
        p+=2
    if m>1:
        table += [(d*m,v*(m-1)) for d,v in table]
    return sorted(table)


def exact_cdf(n,h,left,right,table=None):
    m=right-left
    M=Q(centered_sum(n,h,left,right),n*m)
    if table is None:
        g=sum(gcd(y,n) for y in range(left,right))
    else:
        g=sum(phi*((right-1)//d-(left-1)//d) for d,phi in table)
    half=Q(1,2)-Q(g,2*n*m)
    return [half-M,half,half+M]


class UniformDigits:
    def __init__(self,n,rng):
        self.rng=rng;self.bits=3*n.bit_length()+8;self.value=rng.getrandbits(self.bits)
    def bounds(self):
        return Q(self.value,1<<self.bits),Q(self.value+1,1<<self.bits)
    def label(self,cdf):
        for i,threshold in enumerate(cdf):
            while True:
                low,high=self.bounds()
                if high<=threshold:return i
                if low>=threshold:break
                self.value=2*self.value+self.rng.getrandbits(1);self.bits+=1
        return len(cdf)


def sample(n,t,rng=None,stats=None):
    """Returns (1{AX<=N/2},1{(A+h)X<=N/2}); both latent A and X are hidden."""
    if n<3 or n%2==0 or not 1<=t<n:
        raise ValueError('expected odd N>=3 and 1<=address<N')
    rng=SystemRandom() if rng is None else rng
    h=golden_lag(n); q=n//gcd(h,n)
    m0=Q(q*q-1,4*q*q)
    base=[Q(1,2)-m0,Q(1,2),Q(1,2)+m0]
    ticket=UniformDigits(n,rng);lo,hi=ticket.bounds()
    eta=min(max(left-hi,lo-left,Q(0)) for left in base)
    # 2/floor(sqrt N) is a rational upper bound for 2/sqrt N.
    if eta<=Q(2,isqrt(n)):
        ds=divisor_table(n)
        left=max(d for d,_ in ds if d<=t)
        right=min(d for d,_ in ds if d>t)
        cdf=exact_cdf(n,h,left,right,ds)
        branch='rare_full_factor'
    else:
        radius=min(n,(2*(8*n.bit_length()+1))//eta+1)
        left=next((d for d in range(t,max(0,t-radius-1),-1) if n%d==0),None)
        right=None if left is None else next((d for d in range(t+1,min(n,t+radius)+1) if n%d==0),None)
        if left is None or right is None:
            cdf=base;branch='baseline'
        else:
            cdf=exact_cdf(n,h,left,right);branch='local'
    if stats is not None:
        stats[branch]+=1
    label=ticket.label(cdf)
    return label//2,label%2
