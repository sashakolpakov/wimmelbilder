from collections import Counter
from itertools import combinations,product
from math import gcd,pi
import json
import numpy as np
from flint import fmpz
from shell import formal,mixed,true_sites,search


def chi(t,p):
    if t%p==0:return 0
    return 1 if pow(t%p,(p-1)//2,p)==1 else -1


def jac(t,n):
    return int(fmpz(t).jacobi(n))


def proj(n,p,q,x,shift):
    a,b=shift,shift+1
    return n*((x==a)-(x==b))-p*((x%p==a)-(x%p==b))-q*((x%q==a)-(x%q==b))


def eta(z,m):
    return np.exp(2j*pi*((z%m)/m))


def native(p,q):
    n=p*q
    v=mixed(p,q)
    ids=true_sites(n,v)
    x=np.arange(n)
    observed=[]
    for j in range(n):
        numerator=proj(n,p,q,j,0)*proj(n,p,q,j,2)
        assert numerator%n==0
        observed.append(numerator//n)
    assert [(j,s) for j,s in enumerate(observed) if s]==ids
    signal=np.abs(np.fft.ifft(observed))**2*n/8
    e=(1+v)*pow(2,-1,n)%n
    xx,yy=eta(x*e,n),eta(x*((1-e)%n),n)
    predicted=np.abs((1-xx)*(1-yy)*(xx**2+yy**2))**2/(8*n)
    assert max(abs(signal-predicted))<1e-8
    assert np.all(np.isclose(predicted[gcds(n)>1],0,atol=1e-16))
    assert np.all(predicted[gcds(n)==1]>0)
    star=np.exp(2j*pi*x/n)
    base=(1+0.5*np.real(star))/n
    groups={}
    for a,b,s in formal():groups.setdefault(b,[]).append((a,s))
    from_groups=sum(abs(sum(s*eta(x*(a*pow(2,-1,n)%n),n) for a,s in powers))**2 for powers in groups.values())/(8*n)
    assert max(abs(base-from_groups))<1e-8
    checks=proper=0
    for u,K in product((1,2),(2,5,11)):
        public_modes={0,u%n,(-u)%n}
        diffs={u*(a-b)%n for a,_ in ids for b,_ in ids}
        unknown={min(h,n-h) for h in diffs-public_modes}
        D=max(1,min(unknown)-1)
        stats=Counter()
        fs=search(n,u,0,D,stats,direct=True)
        if fs:
            assert all(1<g<n and n%g==0 for g in fs);proper+=1
        else:
            for i in range(K):
                lo,hi=i*n//K,(i+1)*n//K
                inds=u*np.arange(lo,hi)%n
                assert abs(signal[inds].sum()-base[inds].sum())<=7/(2*D)+1e-8
        checks+=1
    total_signed_by_orientation=Counter()
    for j,s in ids:
        E=j*(j-1)*(7-2*j)*pow(6,-1,n)%n
        w=(2*E-1)%n
        assert w in (v,-v%n)
        total_signed_by_orientation[w]+=s
    assert list(total_signed_by_orientation.values())==[0,0]
    return dict(n=n,sites=len(ids),frequencies=n,unit_frequencies=int((gcds(n)==1).sum()),window_checks=checks,proper=proper)


def gcds(n):
    return np.gcd(np.arange(n),n)


def bridge(p,q):
    n=p*q
    M=n*n
    v=mixed(p,q)
    rs=(1,n-1,v,-v%n)
    lifts={s:(s+n*(((1-s*s)//n)*pow(2*s,-1,n)%n))%M for s in rs}
    assert all(w*w%M==1 for w in lifts.values())
    j=np.arange(n)
    momentum=eta(v*j,n)
    folds=(1+np.cos(2*pi*(2*v*j%n)/n))/n
    all_h=2*np.real(eta(v*j,n))-2*np.real(eta(j,n))
    # Includes both signs; the square differences of the cosines average to one.
    assert abs(np.mean(all_h**2)/4-1)<1e-8
    assert max(abs(all_h[gcds(n)>1]))<1e-8
    trials=0
    for a,h in product((1,2),(1,2,3)):
        F=sum(eta(a*lifts[s],M)*eta(j*s,n) for s in rs)
        G=np.roll(F,h)+np.roll(F,-h)-2*np.real(eta(h,n))*F
        expected=all_h[h]*(eta(a*lifts[v],M)*momentum+eta(a*lifts[-v%n],M)*np.conj(momentum))
        assert max(abs(G-expected))<1e-8
        nu=abs(G)**2/(2*n*all_h[h]**2)
        assert abs(nu.sum()-1)<1e-8
        diff=np.real(np.fft.ifft(abs(np.fft.fft(nu))**2))
        assert max(abs(diff-(folds+1/n)/2))<1e-8
        trials+=1
    return dict(n=n,trials=trials,phase_cancellation_cells=n*trials)


def marks(p,q):
    n=p*q
    v=mixed(p,q)
    tags=true_sites(n,v)
    units=[t for t in range(1,n) if gcd(t,n)==1]
    squares={t*t%n for t in units}
    words=Counter()
    for x,_ in tags:
        E=x*(x-1)*(7-2*x)*pow(6,-1,n)%n
        chosen=p if E%p==1 else q
        word=tuple(jac(1+(t-1)*E,n) for t in units)
        assert all(z==chi(t,chosen) for z,t in zip(word,units))
        words[word]+=1
    expected=Counter()
    for d in (p,q):expected[tuple(chi(t,d) for t in units)]+=4
    assert words==expected
    positives=[t for t in units if jac(t,n)==1]
    assert all((chi(t,p)==1)==(t in squares) and chi(t,p)==chi(t,q) for t in positives)
    explicit=0
    for g in [u for u in units if jac(u,n)==-1][:2]:
        ts=[pow(g,e,n)*s*s%n for e,s in product(range(4),(1,2,3))]
        real=Counter(tuple(chi(t,d) for t in ts) for d in (p,q))
        ideal=Counter(tuple(z**e for e,s in product(range(4),(1,2,3))) for z in (-1,1))
        assert real==ideal
        explicit+=len(ts)
    return dict(n=n,site_unit_pairs=8*len(units),positive_QR_tests=len(positives),witness_bank_letters=explicit)


def large():
    p,q=(2**61-1),(2**89-1)
    n=p*q
    v=mixed(p,q)
    out=[]
    for planted,u in ((False,1),(True,(2**19+1)*pow(2*v,-1,n)%n)):
        stats=Counter()
        fs=search(n,u,0,2**20,stats)
        assert all(1<g<n and n%g==0 for g in fs)
        if planted:assert fs
        out.append(dict(n=n,planted=planted,u=u,factors=fs,stats=dict(stats)))
    return out


if __name__=='__main__':
    pairs=((5,7),(7,11),(11,13),(13,17),(19,23))
    print(json.dumps(dict(native=[native(*z) for z in pairs],bridge=[bridge(*z) for z in pairs],
                          marks=[marks(*z) for z in pairs],large=large()),indent=2,sort_keys=True))
