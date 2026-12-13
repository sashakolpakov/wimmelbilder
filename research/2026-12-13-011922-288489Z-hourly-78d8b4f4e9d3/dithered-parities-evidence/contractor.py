"""Public factor-or-Fourier certificate for a hidden mixed square root.

The short-root certificate adapts the public selected-log-band `band.py`
(SHA3dfd11fdaa14f76408f84b10b8e21dccc10f0152f956738422df2bbc18f6b26f).
No hidden root or native factor is accepted by this module's supplier API.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import gcd,isqrt
from flint import fmpz_mat,fmpz_poly


def centered(x,n):
    x%=n
    return x if x<=n//2 else x-n


def short_roots(n,a,c,lo,hi):
    """All roots of (y-a)^2=c^2 on a short signed tile, with a certificate."""
    center=(lo+hi)//2;radius=max(center-lo,hi-center)
    if radius==0:
        roots=[center] if ((center-a)**2-c*c)%n==0 else []
        return roots,{'dimension':0,'radius':0,'multiplicity':0,'l1':0}
    f=fmpz_poly([((center-a)**2-c*c)%n,2*(center-a)%n,1])
    maximum=max(2,n.bit_length())
    multiplicities=[];m=2
    while m<maximum:multiplicities.append(m);m*=2
    multiplicities.append(maximum)
    for m in multiplicities:
        dim=2*m+2;rows=[]
        for i in range(m+1):
            pol=f**i*n**(m-i)
            for j in (0,1):
                rows.append([int(pol[t-j])*radius**t if j<=t<=j+pol.degree() else 0
                             for t in range(dim)])
        reduced=fmpz_mat(rows).lll(delta=.99,eta=.51)
        for i in range(min(dim,4)):
            vector=[int(reduced[i,j]) for j in range(dim)]
            norm=sum(map(abs,vector))
            if not 0<norm<n**m:continue
            h=[v//radius**j for j,v in enumerate(vector)]
            assert all(h[j]*radius**j==v for j,v in enumerate(vector))
            roots=sorted(center+int(z) for z,_ in fmpz_poly(h).roots()
                         if lo<=center+int(z)<=hi and ((center+int(z)-a)**2-c*c)%n==0)
            return roots,{'dimension':dim,'radius':radius,'multiplicity':m,'l1':norm}
    raise ArithmeticError('No complete short-root certificate at the registered bound')


@dataclass(frozen=True)
class Feature:
    a:int
    b:int
    c:int
    start:int
    length:int

    def label(self,n,t,z):
        return int((self.a*t+self.b*z+self.c-self.start)%n<self.length)


def certify(n,t0,d,H,features,D,eta,window=None,audit=None):
    assert n>1 and n%2 and H>=1 and D>=1 and 0<eta<1
    assert window is None or 0<=window[0]<=window[1]<=H
    for u in [d]+[f.b for f in features]:
        g=gcd(u,n)
        if 1<g<n:return {'factor':g,'reason':'input nonunit'}
        if g!=1:raise ValueError('unit stride and unit feature coefficients required')
    period_shortcut=window is None and H%n==0
    Y=0 if period_shortcut else min(n//2,(n*eta.denominator)//(2*H*eta.numerator))
    block=max(1,isqrt(n)//64)
    stats={'modes':0,'C_zero':0,'root_listings':0,'max_dimension':0,
           'Y':Y,'period_shortcut':period_shortcut}
    for h in product(range(-D,D+1),repeat=len(features)):
        A=sum(k*f.a for k,f in zip(h,features))%n
        C=sum(k*f.b for k,f in zip(h,features))%n
        stats['modes']+=1
        if C==0:stats['C_zero']+=1;continue
        g=gcd(C,n)
        if g>1:return dict(stats,factor=g,reason='frequency nonunit',frequency=h)
        a=d*A%n;c=d*C%n
        for lo in range(-Y,Y+1,block):
            hi=min(Y,lo+block-1)
            roots,certificate=short_roots(n,a,c,lo,hi)
            stats['root_listings']+=1
            stats['max_dimension']=max(stats['max_dimension'],certificate['dimension'])
            if audit is not None:audit(n,a,c,lo,hi,roots,certificate)
            for y in roots:
                if (y-a-c)%n==0 or (y-a+c)%n==0:continue
                factor=gcd(y-a-c,n)
                assert 1<factor<n and n%factor==0
                return dict(stats,factor=factor,reason='mixed short alias',frequency=h,alias=y)
    return dict(stats,clear=True)


def hard_tv_bound(n,r,D,delta,eta,window=False):
    width=(delta.numerator*n+delta.denominator-1)//delta.denominator
    tail=min(F(1),F(n,2*(D+1)*max(1,width)))
    if tail>=1:return F(1)
    b1=min(F(1),F(4*width+2,n))
    b2=min(F(1),F(8*width+2,n))
    actual=min(F(1),(b2+eta*(2*D+1))/(1-tail)+tail)
    baseline=min(F(1),b1+tail)
    middle=eta*(1+4*D)**r*F(3 if window else 1,2)
    return min(F(1),r*(actual+baseline)+middle)


def parameters(r,epsilon):
    assert r>=1 and 0<epsilon<1
    delta=epsilon/(256*r)
    x=F(65536*r*r)/(epsilon*epsilon)
    D=(x.numerator+x.denominator-1)//x.denominator
    eta=min(delta/(2*D+1),epsilon/(12*(1+4*D)**r))
    return D,delta,eta


def baseline(n,t0,d,H,features,rng,window=None):
    j=rng.randrange(H);t=(t0+d*j)%n;z=rng.randrange(n)
    labels=tuple(f.label(n,t,z) for f in features)
    if window is not None:labels+=(int(window[0]<=j<window[1]),)
    return labels


def supply(n,t0,d,H,features,epsilon,rng,window=None,audit=None):
    D,delta,eta=parameters(len(features),epsilon)
    if n<=8*D+8:
        for k in range(2,isqrt(n)+1):
            if n%k==0:return {'factor':k,'reason':'public small-input branch'}
        raise ValueError('input has no promised mixed-root law')
    result=certify(n,t0,d,H,features,D,eta,window,audit)
    if 'factor' in result:return result
    bound=hard_tv_bound(n,len(features),D,delta,eta,window is not None)
    assert bound<=epsilon
    return {'labels':baseline(n,t0,d,H,features,rng,window),
            'certificate':result,'tv_bound':[bound.numerator,bound.denominator]}
