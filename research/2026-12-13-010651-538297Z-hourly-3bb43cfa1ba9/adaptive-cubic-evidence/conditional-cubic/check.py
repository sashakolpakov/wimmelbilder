from itertools import combinations
from collections import Counter
from math import gcd,isqrt,pi
import json
import numpy as np
from small_roots import window


def low(n,a,r):
    return 3*a*(r*r-1)*pow(2,-1,n)%n


def phase(n,a,b,r):
    M=n*n
    return (a*(3*r-r**3)*pow(2,-1,M)+b*r)%M


def eta(value,m):
    return np.exp(2j*pi*(value%m)/m)


def hensel(n,a,b,r):
    M=n*n
    c=(1+2*b*pow(3*a,-1,M))%M
    assert (c-r*r)%n==0
    s=r+n*(((c-r*r)//n)*pow(2*r,-1,n)%n)
    assert s*s%M==c
    return s


def crt(p,q,r,s):
    return (r+p*((s-r)*pow(p,-1,q)%q))%(p*q)


def known_roots(p,q,r):
    return sorted({crt(p,q,i,j) for i in (r,-r) for j in (r,-r)})


def cases(p,q,a):
    n=p*q
    M=n*n
    fs=np.array([eta(phase(n,a,0,r),M) for r in range(M)])
    full=np.abs(np.fft.ifft(fs))**2
    j=np.arange(n)
    accepted=unit=partial=compared=0
    for b in range(n):
        rs=[r for r in range(n) if low(n,a,r)==b]
        actual=full[b::n]
        assert abs(actual.sum()-len(rs)/n)<1e-8
        if not rs:
            continue
        direct=np.abs(sum(eta(phase(n,a,b,r),M)*np.exp(2j*pi*((r*j)%n)/n) for r in rs))**2/(n*len(rs))
        assert np.max(np.abs(direct-actual/actual.sum()))<1e-8
        accepted+=len(rs)
        for r in rs:
            if gcd(r,n)!=1:
                assert sorted({r,(-r)%n})==rs
                partial+=1
                continue
            unit+=1
            s=hensel(n,a,b,r)
            zs=[hensel(n,1,0,z) for z in known_roots(p,q,1)]
            # hensel(n,1,0,.) lifts a root of 1.
            amp=sum(eta(a*s**3*z,M)*np.exp(2j*pi*(((s*z%n)*j)%n)/n) for z in zs)
            assert np.max(np.abs(np.abs(amp)**2/(4*n)-direct))<1e-8
            pos_phase=eta(phase(n,a,b,r)-phase(n,a,b,(-r)%n),M)
            baseline=(1+0.5*(pos_phase*np.exp(2j*pi*((2*r*j)%n)/n)).real)/n
            assert abs(baseline.sum()-1)<1e-11 and baseline.min()>=.499999/n
            for stride in (1,2,n-1):
                hh=[(stride*(x-y))%n for x,y in combinations(rs,2) if {x,y}!={r,(-r)%n}]
                D=min(min(h,n-h) for h in hh)-1
                for K in (2,3,7):
                    tr=[]; pub=[]
                    for k in range(K):
                        inds=(3+stride*np.arange(k*n//K,(k+1)*n//K))%n
                        tr.append(direct[inds].sum());pub.append(baseline[inds].sum())
                    e=np.abs(np.array(tr)-np.array(pub))
                    assert D==0 or e.max()<=5/(4*D)+1e-8
                    assert D==0 or .5*e.sum()<=5*K/(8*D)+1e-8
                    compared+=1
    return dict(n=n,a=a,root_addresses=accepted,unit_addresses=unit,nonunit_addresses=partial,
                exact_dft_cells=M,baseline_partition_checks=compared)


def large():
    p,q=2**61-1,2**89-1
    n=p*q
    v=crt(p,q,1,-1)
    answers=[]
    for design,r in [('fixed',1),('planted',(2**23+1)*pow(2*v,-1,n)%n)]:
        stats=dict(scanned=0,certified_tiles=0,max_dimension=0)
        roots,fs=window(n,r,1,2**24,stats)
        native=known_roots(p,q,r)
        differences={(s-t)%n for s in native for t in native}
        reference={h if h<=n//2 else h-n for h in differences if min(h,n-h)<=2**24}
        assert roots==reference
        assert fs==([p,q] if design=='planted' else [])
        answers.append(dict(design=design,r=r,roots=sorted(roots),factors=fs,stats=stats))
    return answers


if __name__=='__main__':
    print(json.dumps(dict(cubic=[cases(p,q,a) for p,q in [(5,7),(5,11),(7,11),(11,13)]
                                for a in (1,2)],large=large()),indent=2,sort_keys=True))
