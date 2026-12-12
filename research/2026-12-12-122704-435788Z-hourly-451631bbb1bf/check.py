"""Synthetic exact-count oracle for the fixed two-modulus receiver, Python 3.9+."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
import argparse
import json


def factors_small(x):
    factors = Counter()
    d = 2
    while d*d <= x:
        while x % d == 0:
            factors[d] += 1
            x //= d
        d += 1
    if x > 1:
        factors[x] += 1
    return factors


def value(factors):
    return prod(p**e for p, e in factors.items())


def lucas_lehmer(exponent):
    m = 2**exponent-1
    u = 4
    for _ in range(exponent-2):
        u = (u*u-2) % m
    return u == 0


def divisors(factors, cap):
    # Test-only full divisor enumeration, pruned above the smaller-operand cutoff.
    entries = sorted(factors.items(), reverse=True)

    def generate(i, d):
        if i == len(entries):
            yield d
            return
        p, e = entries[i]
        for _ in range(e+1):
            if d > cap:
                break
            yield from generate(i+1, d)
            d *= p

    return generate(0, 1)


def half_sums(factors, stop, native):
    w = value(factors)
    all_j, split_j = [], []
    for d in divisors(factors, isqrt(w)):
        e = w//d
        assert d*e == w and d < e
        j = (d+e)//2
        if j <= stop:
            all_j.append(j)
            if 1 < gcd(d, native) < native or 1 < gcd(e, native) < native:
                split_j.append(j)
    return sorted(all_j), sorted(split_j)


def choose_ratio(k, target):
    ratio = Fraction(1)
    d = e = 1
    for i in range(1,k+1):
        a, b = 2**i+1, 2**i+3
        choices = [(a*a,b*b), (a*b,a*b), (b*b,a*a)]
        def error(choice):
            signed_factor = ratio*Fraction(*choice)/target
            return max(signed_factor, 1/signed_factor)
        dd, ee = min(choices,key=error)
        d *= dd
        e *= ee
        ratio *= Fraction(dd,ee)
    return d,e


def work(fixture, native, final_convention=False):
    n = value(native)
    k, M = 0, 1
    pad_factors = Counter()
    while True:
        a, b = 2**(k+1)+1,2**(k+1)+3
        U = M*(a*b)**2
        if U**4 > n:
            break
        k += 1
        M = U
        for t in (a,a,b,b):
            pad_factors.update(factors_small(t))
    assert value(pad_factors) == M and k>=2
    result = {'fixture':fixture,'n_bits':n.bit_length(),'k':k}
    if (early:=gcd(n,M))!=1:
        assert 1<early<n
        result['early_factor']=str(early)
        return result
    S = 1
    threshold = 3*n if final_convention else n
    while 3**S<threshold:
        S += 2
    pad_factors[3] += S
    K = 3**S*M
    w = n*n*K
    wf = pad_factors+native+native
    assert value(wf)==w and not isqrt(w)**2==w and not isqrt(K)**2==K
    denom = 4**(k-1)
    J = isqrt(w*(denom+1)//denom)
    # d >= J-sqrt(J²−w)>K follows from K<J and w>2JK−K².
    assert K<J and w>2*J*K-K*K and J*J<2*w
    wj, good = half_sums(wf, J, n)
    Kj, _ = half_sums(pad_factors,J//n,n)
    sites = {0,J}
    for site in wj+[d*n for d in Kj]:
        sites.update([site-1,site])
    for x in sites:
        assert bisect_right(wj,x)-bisect_right(Kj,x//n)==bisect_right(good,x)
    tables={w:wj,K:Kj}
    calls=Counter()
    def count(mod,j):
        if j*j<mod:
            return 0
        assert j*j*denom<=mod*(denom+1) and j*j<2*mod
        truth = bisect_right(tables[mod],j)
        for error in (-1,1):
            response=1+4*j-8*truth+error
            assert round(Fraction(1+4*j-response,8))==truth
        calls[mod]+=1
        return truth
    def difference(j):
        return count(w,j)-count(K,j//n)
    assert difference(J)>0 and good
    low, high=0,J
    while high-low>1:
        mid=(low+high)//2
        if difference(mid):
            high=mid
        else:
            low=mid
    assert high==good[0]
    disc=high*high-w
    root=isqrt(disc)
    assert root*root==disc
    factor=next(d for d in (gcd(high-root,n),gcd(high+root,n)) if 1<d<n)
    p=min(native)
    def objective(s):
        r=Fraction(p*p,3**s)
        return max(r,1/r)
    s=min(range(1,S+1,2), key=objective)
    target=Fraction(p*p,3**s)
    assert Fraction(1,3)<=target<=3
    d,e=choose_ratio(k,target)
    assert d*e==M
    dd=(n//p)*3**((S+s)//2)*d
    ee=n*p*3**((S-s)//2)*e
    assert dd*ee==w and gcd(dd,n)==n//p and dd+ee<=2*J
    return dict(result,S=S,proof_s=s,spare_three_exponent=(S-s)//2,w_bits=w.bit_length(),
                baseline_pairs=len(Kj),all_pairs=len(wj),splitting_pairs=len(good),
                endpoints_checked=len(sites),w_calls=calls[w],auxiliary_calls=calls[K],
                recovered_factor=str(factor))


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument("--paper", action="store_true", help="use the final, larger odd exponent")
    args = parser.parse_args()
    for b in (61,89,107,127):
        assert lucas_lehmer(b)
    fixtures=[
        ('M61*M89',Counter({2**61-1:1,2**89-1:1})),
        ('M107*M127',Counter({2**107-1:1,2**127-1:1})),
        ('11^25',Counter({11:25})),
        ('101^6*103^7',Counter({101:6,103:7})),
        ('101^16*103^8',Counter({101:16,103:8})),
        ('5*101^20',Counter({5:1,101:20})),
    ]
    print(json.dumps([work(s,f,args.paper) for s,f in fixtures],indent=2,sort_keys=True))
