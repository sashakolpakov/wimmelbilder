import json
from collections import Counter
from fractions import Fraction
from math import isqrt,prod
from random import Random
from sampler import (canonical_test,ceil_div,ceil_sqrt_ratio,factored_interval,
                     is_prime, positive_reading, trial_factors)


def interval_tests():
    stats=Counter()
    for a in (20,100,512,1000,2048,8192):
        for h in (1,7,16,33,64,120,256,512):
            if h>a: continue
            y=ceil_div(4*(a+h),h)
            if a<=2*y*y:
                for x in range(a,a+h+1):
                    fs=trial_factors(x)
                    assert prod(fs)==x and all(is_prime(p) for p in fs)
                stats['direct_intervals']+=1
                continue
            mass=Counter()
            l=h.bit_length()
            for b in range(l):
                base=2**b;size=1+h//base
                for m in range(base,2*base):
                    mf=trial_factors(m)
                    for u in range(size):
                        r=ceil_div(a,m)+u
                        if m*r>a+h or r<y: continue
                        result=canonical_test(mf,r,y)
                        if result is None: continue
                        branch,fs=result
                        assert prod(fs)==m*r and fs==sorted(fs)
                        if branch=='largest_prime':
                            assert r==max(fs)>y
                            stats['repeated_largest']+=fs.count(r)>1
                        else:
                            pref=1
                            for z in fs:
                                pref*=z
                                if pref>=y: break
                            assert pref==r and max(fs)<=y and r<=y*y
                            stats['equal_prime_boundary']+=bool(mf and trial_factors(r)[-1]==mf[0])
                        stats['m_equal_one']+=m==1
                        stats[branch]+=1
                        mass[m*r]+=Fraction(1,l*base*size)*Fraction(base*size,2*h)
            assert set(mass)==set(range(a,a+h+1))
            assert set(mass.values())=={Fraction(1,2*h*l)}
            stats['rectangular_intervals']+=1
            stats['exact_output_masses']+=len(mass)
    return stats


def shell_tests():
    stats=Counter()
    for X in (64,256,1024,4096):
        for den in (16,8,4):
            p=ceil_sqrt_ratio(X,1); G=ceil_sqrt_ratio(16*p*p,den)
            F=ceil_div(2*p,den)+2
            ds=range(max(1,p//2),2*p+1)
            num=len(ds)*G*F
            actual={}
            for w in range(X+1,2*X,2):
                root=isqrt(w)
                if root*root==w: continue
                C=0
                for j in range(root+1,isqrt(w*(den+1)//den)+1):
                    k=j*j-w
                    C+=isqrt(k)**2==k
                    if C: actual[w,j]=C
            observed=Counter()
            for d in ds:
                for e in range(d+1,d+G+1):
                    w=d*e
                    root=isqrt(w)
                    if not X<=w<2*X or w%2==0 or root*root==w: continue
                    for j in range(root+1,root+F+1):
                        if j*j*den<=w*(den+1) and d+e<=2*j:
                            observed[w,j]+=1
            assert dict(observed)==actual
            for pair,c in observed.items():
                assert c*Fraction(1,num*c)==Fraction(1,num)
                stats['multiple_witness_pairs']+=c>1
                stats['square_endpoint_pairs']+=pair[1]**2*den==pair[0]*(den+1)
            stats['exact_positive_pair_masses']+=len(actual)
            stats['witness_triples']+=sum(observed.values())
            stats['shells']+=1
            stats['empty_shells']+=not bool(actual)
    return stats


def smoke():
    rng=Random(601218)
    stats=Counter();cases=[]
    for a,h in ((1000,120),(20000,512),(2**36,2**23)):
        xs=[]
        for _ in range(12):
            x,fs=factored_interval(a,h,rng,stats)
            assert a<=x<=a+h and prod(fs)==x and all(is_prime(p) for p in fs)
            xs.append(x)
        cases.append(dict(a=a,h=h,draws=xs))
    rows=[]
    for _ in range(8):
        w,j,fs,d=positive_reading(2**20,1,16,rng,stats)
        assert prod(fs)==w and all(is_prime(p) for p in fs)
        assert w%d==0 and d*d<w and d+w//d<=2*j and w<=j*j<=17*w//16
        exact=sum(v*v<w and w%v==0 and v+w//v<=2*j for v in range(1,isqrt(w)+1))
        assert exact>=1
        rows.append([w,j,d,exact])
    return dict(intervals=cases,positive=rows,counts=stats)
print(json.dumps(dict(interval=interval_tests(),shell=shell_tests(),smoke=smoke()),indent=2,sort_keys=True))
