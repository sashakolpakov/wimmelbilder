from collections import defaultdict
from fractions import Fraction
from math import gcd, isqrt
import json


def sign(i):
    return 1 if i%2 == 0 else -1


def energy(m,j):
    hist = defaultdict(int)
    for i in range(-j,j+1):
        hist[i*i%m] += sign(i)
    return sum(v*v for v in hist.values())


def variance(m,j):
    hist = defaultdict(int)
    for i in range(-j,j+1):
        hist[i*i%m] += sign(i)
    coeff = defaultdict(int)
    for r,x in hist.items():
        for s,y in hist.items():
            coeff[(r-s)%m] += x*y
    assert coeff[0] == energy(m,j)
    return sum(v*v for k,v in coeff.items() if k)


counts = {}
physical = 0
for m in range(3,82,2):
    bstar = (m-1)//2
    inv4 = pow(4,-1,m)
    for j in range(isqrt(2*m-1)+1):
        for t in range(m):
            lhs = [0]*m
            rhs = [0]*m
            for x in range(m):
                lhs[t*x*(x-1)%m] += sign((x+bstar+j)%m)
            for i in range(-j,j+1):
                rhs[t*(i*i-inv4)%m] += sign(j+i)
            assert lhs == rhs, (m,j,t)
            physical += 1
counts['physical_shift_histograms'] = physical

pairs = variance_controls = 0
for m in range(3,256,2):
    for j in range(isqrt(2*m-1)+1):
        R = sum(1 for d in range(1,isqrt(m)+1) if m%d == 0 and d*d<m and d+m//d<=2*j)
        square = isqrt(m)**2 == m and isqrt(m)<=j
        assert energy(m,j) == 1+4*j-8*R-4*square, (m,j)
        if 2*j*j<m:
            assert variance(m,j) >= 16*j*j-8*j
            variance_controls += 1
        pairs += 1
counts['exact_factor_pair_formulas'] = pairs
counts['subthreshold_variance_bounds'] = variance_controls


def nearest(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


def receiver(n):
    assert n%2 and n%3 and isqrt(n)**2 != n
    calls = 0
    r3 = 1
    s = 0
    while r3<=n:
        m = r3*n
        known = [(3**r,3**(s-r)*n) for r in range(s+1)]
        assert len({tuple(sorted(v)) for v in known}) == s+1
        def reading(j):
            nonlocal calls
            calls += 1
            perturbation = 1 if calls%2 else -1
            observed = energy(m,j)+perturbation
            all_pairs = nearest(Fraction(1+4*j-observed,8))
            useful = all_pairs-sum(u+v<=2*j for u,v in known)
            assert useful>=0
            return useful
        hi = isqrt(2*m-1)
        if reading(hi):
            lo = isqrt(m)
            assert energy(m,lo) == 1+4*lo
            while hi-lo>1:
                mid = (hi+lo)//2
                if reading(mid):
                    hi = mid
                else:
                    lo = mid
            disc = hi*hi-m
            k = isqrt(disc)
            assert k*k == disc
            d,e = hi-k,hi+k
            assert d*e == m
            f = gcd(d,n)
            assert 1<f<n and n%f == 0
            return {'n':n,'s':s,'modulus':m,'first_index':hi,'pair':[d,e],'factor':f,'readings':calls}
        r3 *= 3
        s += 1
    raise AssertionError(('no witness',n))

recoveries = [receiver(n) for n in (35,55,77,91,125,143,221,245,505,539,665,1001,1477)]
counts['padded_receiver_fixtures'] = len(recoveries)
var_rows = []
for m in (35,55,77,91,143):
    for j in sorted({isqrt(m),isqrt(2*m-1)}):
        var_rows.append({'m':m,'j':j,'mean':energy(m,j),'variance':variance(m,j)})

def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))

gap_cases = 0
for p,q in ((101,199),(1009,1999)):
    assert prime(p) and prime(q) and Fraction(188,100)<Fraction(q,p)<2
    r3 = 1
    s = 0
    while r3<=p*q:
        for r in range(s+1):
            u,v = 3**r*p,3**(s-r)*q
            assert 2*max(u,v)>=3*min(u,v)
            gap_cases += 1
        r3 *= 3
        s += 1
counts['all_power_three_pair_gap_checks'] = gap_cases
print(json.dumps({'status':'PASS','counts':counts,'receiver_results':recoveries,'literal_estimator_variances':var_rows},indent=2,sort_keys=True))
