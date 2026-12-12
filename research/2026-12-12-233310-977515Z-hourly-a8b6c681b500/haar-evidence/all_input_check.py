from fractions import Fraction
from math import gcd,lcm
from flint import arb,acb,ctx
import json
ctx.prec=192

def ar(q):return arb(q.numerator)/q.denominator if isinstance(q,Fraction) else arb(q)
def root(h,n):
    x=arb(2*(h%n))/n
    return acb(x.cos_pi(),x.sin_pi())
def profile(u,n,cs):
    f=sum((c*root(j*u,n) for j,c in enumerate(cs)),acb(0))/sum(map(abs,cs))
    return (f*f.conjugate()).real
def zero(x):assert x.contains(0) and x.abs_upper()<arb(2)**-130,str(x)
def phi_mu(n):
    m=n;phi=n;mu=1;p=2
    while p*p<=m:
        if m%p==0:
            phi=phi//p*(p-1);e=0
            while m%p==0:m//=p;e+=1
            mu=0 if e>1 else -mu
        p+=1
    if m>1:phi=phi//m*(m-1);mu=-mu
    return phi,mu

haar=[];transfer=[];powering=[]
for n in (5,7,15,25,27,35,45,77,105,143,175,385,1001):
    phi,mu=phi_mu(n)
    for cs in ((1,-1),(1,1,1),(1,-2,1)):
        assert all(gcd(i-j,n)==1 for i in range(len(cs)) for j in range(i))
        R=Fraction(sum(cs)**2,sum(c*c for c in cs))
        truth=1-Fraction(phi,n)+Fraction(mu,n)-Fraction(mu+1,n)*R
        g=[profile(u,n,cs) for u in range(n)]
        Z=sum(g,arb(0))/n
        hit=sum((g[u] for u in range(n) if 1<gcd(u,n)<n),arb(0))/(n*Z)
        zero(hit-ar(truth))
        baseline=1-Fraction(phi+1,n)
        assert truth-baseline<=Fraction(2,n)
        haar.append({'n':n,'phi_reference':phi,'mu_reference':mu,'coefficients':cs,'probability':str(truth),'baseline':str(baseline),'gain':str(truth-baseline)})

for n in (25,27,35,77,105):
    m=8*n*n;phi,mu=phi_mu(n)
    for rho in (Fraction(1,2),Fraction(1,3)):
        phis=[(ar(1-rho)+ar(rho)*root(h,n))**m for h in range(n)]
        masses=[]
        for u in range(n):
            z=sum((root(-h*u,n)*phis[h] for h in range(n)),acb(0))/n
            zero(z.imag);assert z.real>0;masses.append(z.real)
        zero(sum(masses,arb(0))-1)
        TV=sum(((x-ar(Fraction(1,n))).abs_upper() for x in masses),arb(0))/2
        variance=Fraction(m)*rho*(1-rho);alpha=ar(8*variance/Fraction(n*n))
        delta=(-alpha).exp()/(1-(-3*alpha).exp())
        assert TV<delta
        for cs in ((1,-1),(1,-2,1)):
            g=[profile(u,n,cs) for u in range(n)]
            Z=sum((x*y for x,y in zip(masses,g)),arb(0))
            hit=sum((masses[u]*g[u] for u in range(n) if 1<gcd(u,n)<n),arb(0))/Z
            R=Fraction(sum(cs)**2,sum(c*c for c in cs))
            truth=1-Fraction(phi,n)+Fraction(mu,n)-Fraction(mu+1,n)*R
            effective=Fraction(sum(map(abs,cs))**2,sum(c*c for c in cs))
            bound=ar(effective)*delta/(1-ar(effective)*delta)
            assert (hit-ar(truth)).abs_upper()<bound
            transfer.append({'n':n,'m':m,'rho':str(rho),'coefficients':cs,'TV_upper':str(TV),'analytic_TV_bound':str(delta),'proper_probability':str(hit),'Haar_limit':str(truth),'transfer_bound':str(bound)})

for n,p,q in ((35,5,7),(77,7,11),(143,11,13),(221,13,17)):
    for a in (2,3):
        if gcd(a,n)!=1:continue
        # Actual public orbit; factors appear only after this event calculation.
        order=1;value=a%n
        while value!=1:value=value*a%n;order+=1
        period=lcm(order,2)
        events=[1<gcd(pow(a,u,n)-1,n)<n for u in range(period)]
        base=Fraction(sum(events),period)
        tilted=Fraction(sum(events[u] for u in range(0,period,2)),period//2)
        ds=[]
        for r in (p,q):
            d=1;z=a%r
            while z!=1:z=z*a%r;d+=1
            ds.append(d)
        dp,dq=ds;common=lcm(dp,dq)
        expected_base=Fraction(1,dp)+Fraction(1,dq)-Fraction(2,common)
        expected_tilt=Fraction(2 if dp%2==0 else 1,dp)+Fraction(2 if dq%2==0 else 1,dq)-Fraction(2*(2 if common%2==0 else 1),common)
        assert base==expected_base and tilted==expected_tilt
        powering.append({'n':n,'a':a,'public_orbit_length':order,'native_reference_orders':ds,'uniform_proper':str(base),'even_proper':str(tilted),'gain':str(tilted-base)})

print(json.dumps({'scope':'Forward exact arithmetic event grades; no native factors supplied to filters','haar':haar,'binomial_transfer':transfer,'powering_parity':powering,'failures':[]},indent=2,sort_keys=True))
