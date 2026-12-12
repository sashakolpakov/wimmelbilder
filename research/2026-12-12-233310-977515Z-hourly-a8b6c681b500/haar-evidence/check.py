from fractions import Fraction
from math import comb,gcd
from flint import arb,acb,ctx
import json
ctx.prec=192

def ar(q): return arb(q.numerator)/q.denominator if isinstance(q,Fraction) else arb(q)
def root(a,n):
    t=arb(2*(a%n))/n
    return acb(t.cos_pi(),t.sin_pi())
def profile(k,n,cs):
    f=sum((c*root(j*k,n) for j,c in enumerate(cs)),acb(0))/sum(abs(c) for c in cs)
    return (f*f.conjugate()).real
def certify_zero(x):
    assert x.contains(0) and x.abs_upper()<arb(2)**-140,str(x)
def ceil2(q):
    k=q.numerator.bit_length()-q.denominator.bit_length()
    a=Fraction(2**k) if k>=0 else Fraction(1,2**(-k))
    if a<q:a*=2
    assert q<=a<=2*q
    return a
def lower2(x):
    k=0;y=Fraction(1)
    while not ar(y)<x:
        y/=2;k+=1
    assert x<=4*ar(y)
    return y

fixtures=((35,5,7),(77,7,11),(143,11,13))
banks=((1,-1),(1,1,1),(1,-2,1))
haar=[];envelopes=[];broad=[]
for n,p,q in fixtures:
    for cs in banks:
        g=[profile(k,n,cs) for k in range(n)]
        Z=sum(g,arb(0))/n
        s2=sum(c*c for c in cs);l1=sum(abs(c) for c in cs)
        certify_zero(Z-ar(Fraction(s2,l1*l1)))
        mass=sum((g[k] for k in range(n) if 1<gcd(k,n)<n),arb(0))/n
        expected=Fraction(1,p)+Fraction(1,q)-Fraction(2*sum(cs)**2,n*s2)
        certify_zero(mass/Z-ar(expected))
        haar.append({'n':n,'coefficients':cs,'proper_gcd_probability':str(expected),'baseline':str(Fraction(p+q-2,n)),'direct_interval':str(mass/Z)})
    for m in (7,31,127):
        for rho in (Fraction(1,2),Fraction(1,7)):
            pmf=[Fraction(comb(m,k))*rho**k*(1-rho)**(m-k) for k in range(m+1)]
            assert sum(pmf)==1
            g=[profile(k,n,(1,-2,1)) for k in range(m+1)]
            Z=sum((ar(x)*y for x,y in zip(pmf,g)),arb(0))
            low=lower2(Z);floor=low/(m+1)
            s=[max(ceil2(x),floor) for x in pmf]
            for x,y in zip(pmf,s):assert x<=y<=2*x+floor
            S=sum((ar(x)*y for x,y in zip(s,g)),arb(0))
            assert S<3*Z and Z/S>arb(1)/3
            bands=1+sum(s[k]!=s[k-1] for k in range(1,m+1))
            hit=sum((ar(pmf[k])*g[k] for k in range(m+1) if 1<gcd(k,n)<n),arb(0))/Z
            envelopes.append({'n':n,'m':m,'rho':str(rho),'Z':str(Z),'lower':str(low),'bands':bands,'acceptance':str(Z/S),'proper_gcd_probability':str(hit)})
    m=8*n*n
    phis=[((1+root(h,n))/2)**m for h in range(n)]
    residue=[]
    for k in range(n):
        z=sum((root(-h*k,n)*phis[h] for h in range(n)),acb(0))/n
        certify_zero(z.imag)
        assert z.real>0
        residue.append(z.real)
    certify_zero(sum(residue,arb(0))-1)
    g=[profile(k,n,(1,-1)) for k in range(n)]
    Z=sum((residue[k]*g[k] for k in range(n)),arb(0))
    hit=sum((residue[k]*g[k] for k in range(n) if 1<gcd(k,n)<n),arb(0))/Z
    limit=Fraction(1,p)+Fraction(1,q)
    assert (hit-ar(limit)).abs_upper()<arb('0.00001')
    broad.append({'n':n,'m':m,'probability':str(hit),'Haar_limit':str(limit),'error':str(hit-ar(limit)),'normalization':str(Z)})

guard={'n':35,'frequencies':[0,5],'public_difference_gcd':gcd(35,5)}
assert guard['public_difference_gcd']==5
print(json.dumps({'scope':'Exact identities graded with certified intervals; no complete sampler or factoring claim','haar':haar,'envelopes':envelopes,'broad_binomial':broad,'guard':guard,'failures':[]},indent=2,sort_keys=True))
