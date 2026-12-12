"""Weighted progression characteristics and sharp CDFs. Requires python-flint."""
from fractions import Fraction as F
from flint import acb, arb, fmpq


def circle(k,m):
    sn,cs=arb.sin_cos_pi_fmpq(fmpq(2*(k%m),m))
    return acb(cs,sn)


def progressions(P,T,a):
    s=(P-1)//2
    d=P*a%T
    portions=[]
    for lo,hi,intercept,sign in ((1-s,-1,s,1),(0,s-2,s-1,-1)):
        w=lo+(d-lo)%T
        if w<=hi:
            count=(hi-w)//T+1
            portions.append((w,count,intercept+sign*w,sign*T))
    norm=sum(count*c+b*count*(count-1)//2 for _,count,c,b in portions)
    if not norm:
        raise ValueError("the prescribed native residue is empty")
    return portions,norm


def expectation(P,T,a,k):
    pieces,norm=progressions(P,T,a)
    z=circle(k*T,P)
    val=acb(0)
    for w,N,c,b in pieces:
        if k*T%P==0:
            f,s=acb(N),acb(N*(N-1)//2)
        else:
            zn=circle(k*T*N,P)
            f=(1-zn)/(1-z)
            s=(z-N*zn+(N-1)*zn*z)/((1-z)*(1-z))
        val+=circle(k*w,P)*(c*f+b*s)
    return val/norm


def moments(N,m,a,b):
    """Moments of floor((a*i+b)/m) for i=0,...,N-1."""
    if N==0:
        return 0,0,0
    A,r=divmod(a,m); B,s=divmod(b,m)
    i1=N*(N-1)//2; i2=N*(N-1)*(2*N-1)//6
    y=(r*(N-1)+s)//m
    g=ig=gg=0
    if y:
        u,iu,uu=moments(y,r,m,m-s+r-1)
        g=N*y-u
        ig=y*i1-(uu-u)//2
        gg=N*y*y-2*iu-u
    return A*i1+B*N+g,A*i2+B*i1+ig,A*A*i2+B*B*N+2*A*B*i1+2*A*ig+2*B*g+gg


def exact_cut(P,T,a,k,cut):
    b=-((-cut.numerator*P)//cut.denominator)
    pieces,den=progressions(P,T,a)
    acc=0
    for w,N,c,sl in pieces:
        v,v1,_=moments(N,P,k*T,k*w)
        u,u1,_=moments(N,P,k*T,k*w-b)
        acc+=c*(v-u)+sl*(v1-u1)
    return F(acc,den)


def triangular(x):
    if x<=-F(1,2): return F(0)
    if x<=0: return 2*(x+F(1,2))**2
    if x<F(1,2): return 1-2*(F(1,2)-x)**2
    return F(1)


def resonance_cut(m,slope,shift,cut):
    ans=F(0)
    for j in range(m):
        c=F(j,m)+shift
        if not slope:
            ans+=int(c%1<cut)
            continue
        lo,hi=sorted((c-slope/2,c+slope/2))
        for v in range(int(lo//1)-1,int(hi//1)+2):
            x,y=sorted(((v-c)/slope,(v+cut-c)/slope))
            ans+=triangular(y)-triangular(x)
    return ans/m
