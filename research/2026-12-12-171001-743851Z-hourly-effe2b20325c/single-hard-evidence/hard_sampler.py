"""Sample one hard periodic address label or return a verified factor, at r=0."""
from fractions import Fraction as F
from math import ceil, floor, gcd, isqrt
from flint import fmpz_mod_poly_ctx
from address_base import Ticket,moments
from periodic import bounds

def least_to(n,M):
    """Pollard-Strassen bounded search with composite-ring multipoint evaluation."""
    M=min(M,isqrt(n))
    if M<2:return None
    b=isqrt(M-1)+1
    ring=fmpz_mod_poly_ctx(n)
    X=ring.gen()
    polys=[X+i for i in range(1,b+1)]
    while len(polys)>1:
        polys=[polys[i]*polys[i+1] if i+1<len(polys) else polys[i] for i in range(0,len(polys),2)]
    blocks=M//b
    vals=polys[0].multipoint_evaluate([j*b for j in range(blocks)])
    for j,val in enumerate(vals):
        if gcd(int(val),n)>1:
            return next(d for d in range(max(2,1+j*b),1+(j+1)*b) if n%d==0)
    return next((d for d in range(1+blocks*b,M+1) if n%d==0),None)

def triangle(x):
    x=F(x)
    if x<=-F(1,2):return F(0)
    if x>=F(1,2):return F(1)
    return 2*(x+F(1,2))**2 if x<=0 else 1-2*(F(1,2)-x)**2

def common_cdf(t,h,z,y):
    group=h//gcd(z,h)
    if y==0:return F(ceil(group*t),group)
    # The triangular law is symmetric, also for signed carriers.
    drift=abs(y)/h
    total=F(0)
    for j in range(group):
        start=F(j,group)
        for k in range(floor(start-drift/2),ceil(start+drift/2)+1):
            total+=triangle((k+t-start)/drift)-triangle((k-start)/drift)
    return total/group

def native_cdf(n,c,a,p,t):
    s=(p-1)//2
    b=ceil(c*t)
    step=(-2*a*pow(p,-1,c))%c
    total=0
    for start,length,base,slope in ((1-s,s-1,1,1),(0,s-1,s-1,-1)):
        f,fi,_=moments(length,c,step,start*step)
        g,gi,_=moments(length,c,step,start*step-b)
        total+=base*(f-g)+slope*(fi-gi)
    return F(total,s*(s-1))

def sample(n,c,a,cuts,seed,semiprime=False,max_tests=None,max_bounded=None):
    """The semiprime option assumes a semiprime; optional caps are only for grading."""
    if n<25 or gcd(n,6)!=1 or c<=n or gcd(c,n)!=1:
        raise ValueError('expected a rough native composite and a coprime larger prime pad')
    if list(cuts)!=sorted(set(cuts)) or any(not 0<t<1 for t in cuts):
        raise ValueError('cuts must be increasing internal fractions')
    if a%c==0:return dict(label=0,path='constant',tests=0)
    a%=c
    L=1+n.bit_length()
    ticket=Ticket(seed,(128*n*(1+len(cuts))).bit_length())
    calls=0
    def exact(p,path):
        return dict(label=sum(ticket.cell(native_cdf(n,c,a,p,t)) for t in cuts),path=path,tests=calls)
    H,last=1,0
    while True:
        p=next((j for j in range(max(2,last+1),min(H,isqrt(n))+1) if n%j==0),None)
        if p is not None:return exact(p,'trial')
        found=None
        for h in range(1,H+1):
            low,high=bounds(c,a,h,H)
            lo0,hi0=bounds(c,a,h,last) if h<=last else (low,low-1)
            for z in range(low,high+1):
                if lo0<=z<=hi0:continue
                calls+=1
                if max_tests is not None and calls>max_tests:raise RuntimeError('test cap')
                g=gcd(n,2*a*h+c*z)
                if g==1:continue
                if g<n:
                    if semiprime:return exact(min(g,n//g),'proper-semiprime')
                    return dict(factor=g,path='proper-factor',tests=calls)
                found=(h,z,-F(2*a*h,c)-z)
                break
            if found:break
        if found:break
        if ticket.clear(cuts,F(256*L,H)):
            return dict(label=sum(ticket.cell(t) for t in cuts),path='Haar',tests=calls)
        last,H=H,2*H
    targets=[common_cdf(t,*found) for t in cuts]
    M=H
    while True:
        if ticket.clear(targets,F(512*H,M)):
            return dict(label=sum(ticket.cell(t) for t in targets),path='common-clear',tests=calls)
        M*=2
        if max_bounded is not None and min(M,isqrt(n))>max_bounded:raise RuntimeError('bounded-search cap')
        p=least_to(n,M)
        if p is not None:return exact(p,'common-native')
