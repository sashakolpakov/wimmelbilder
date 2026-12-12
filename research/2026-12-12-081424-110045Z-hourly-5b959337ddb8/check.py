"""Exact radical-field and numerical Walsh checks; requires mpmath."""
from collections import defaultdict
from fractions import Fraction
from math import gcd, isqrt, lcm, prod
import json

from mpmath import mp
mp.dps = 75

def primes(n):
    return [j for j in range(2,n+1) if n % j == 0 and all(j % k for k in range(2,isqrt(j)+1))]

def squarefree(n):
    d = 1
    for p in primes(n):
        while n % (p*p) == 0:
            n //= p*p
        if n % p == 0:
            d *= p
    return d

def jacobi(a,n):
    assert n >= 1 and n % 2
    a %= n
    z = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3,5):
                z = -z
        if a%4 == n%4 == 3:
            z = -z
        a, n = n % a, a
    return z if n == 1 else 0

def legendre(a,p):
    val = pow(a,(p-1)//2,p)
    assert val
    return 1 if val == 1 else -1

def f_value(r, factors):
    return mp.fprod(1+legendre(r,p)/mp.sqrt(p) for p in factors)

def arithmetic_prefix(n, k, factors, units):
    q, t = 4*n, (n+2)**k
    ds = [d for d in range(1,n+1) if prod(factors)%d == 0]
    kernels = [squarefree(x) for x in range(1,t+1)]
    out = []
    for r in units[:4]:
        a = next(v for v in range(r,q,n) if v%4 == 1)
        total = 0
        addresses = 0
        for d in kernels:
            disc = d if d % 4 == 1 else 4*d
            m = lcm(q, disc)
            lifts = [u for u in range(a,m,q) if gcd(u,m)==1]
            raw = [jacobi(d,u) for u in lifts]
            addresses += len(raw)
            value = Fraction(sum(raw),len(raw))
            assert value == (jacobi(r,d) if n%d==0 else 0)
            total += value
        floors = sum(jacobi(r,d)*isqrt(t//d) for d in ds)
        assert total == floors
        residual = abs(floors/mp.sqrt(t)-f_value(r,factors))
        assert residual <= len(ds)/mp.sqrt(t)
        out.append({'r':r,'floor_character_sum':floors,'lift_addresses':addresses,
                    'normalized_residual':mp.nstr(residual,15)})
    return {'K':k, 'T':t, 'rows':out}

def exact_rms(n,units,factors):
    # Sparse vector d -> c for the basis element c/sqrt(d).
    def times(a,b):
        ab=defaultdict(Fraction)
        for d,v in a.items():
            for e,w in b.items():
                g = gcd(d,e)
                ab[(d//g)*(e//g)] += Fraction(v*w,g)
        return {d:v for d,v in ab.items() if v}
    def expand(r,selected):
        out = {1:1}
        for p in selected:
            out = times(out, {1:1,p:legendre(r,p)})
        return out
    moments = []
    for b in (0,3,5,7,11,2*(n+1).bit_length(),2*n):
        squared, uncentered = defaultdict(Fraction), defaultdict(Fraction)
        for r in units:
            whole = expand(r,factors)
            for d, v in whole.items():
                uncentered[d]+=v
            left = expand(r,[p for p in factors if p<=b])
            diff = {d:whole.get(d,0)-left.get(d,0) for d in whole.keys()|left.keys()}
            for d,v in times(diff,diff).items():
                squared[d]+=v
        assert {d:v for d,v in uncentered.items() if v} == {1:len(units)}
        assert all(not v for d,v in squared.items() if d!=1)
        empirical = squared[1]/len(units)
        theory = prod(1+Fraction(1,p) for p in factors if p<=b)*(prod(1+Fraction(1,p) for p in factors if p>b)-1)
        assert empirical==theory
        moments.append([b,str(empirical)])
    return moments

def walsh(n,units,factors,collision,shift):
    def rep(sign):
        return next(r for r in units if [legendre(r,p) for p in factors] == sign)
    h = len(factors)
    us = [rep([-1 if i==j else 1 for i in range(h)]) for j in range(h)]
    if collision:
        us = [rep([-1 if i<2 else 1 for i in range(h)])] + [1]*(h-1)
    if shift == 'none':
        b = 1
    elif collision:
        b = rep([-1]+[1]*(h-1))
    else:
        b = next(r for r in units if legendre(r,factors[0])<0)
    d0=2**h
    z=[]
    for v in range(d0):
        r=b*prod(us[j] for j in range(h) if v & (1<<j))%n
        z.append(mp.log(f_value(r,factors)))
    observed=[mp.fsum(a*(-1)**((v&w).bit_count()) for v,a in enumerate(z))/d0 for w in range(d0)]
    target = [mp.mpf(0)]*d0
    target[0] = mp.fsum(mp.log(1-mp.mpf(1)/p)/2 for p in factors)
    patterns = []
    signed={}
    for p in factors:
        w=sum(1<<j for j,u in enumerate(us) if legendre(u,p)<0)
        target[w]+=legendre(b,p)*mp.atanh(1/mp.sqrt(p))
        patterns.append(w)
        signed[p]=legendre(b,p)
    errors=[abs(x-y) for x,y in zip(observed,target)]
    assert max(errors)<mp.mpf('1e-65')
    recovered = []
    if not collision:
        for w in range(1,d0):
            if abs(observed[w])>1/(2*mp.sqrt(n)):
                recovered.append(int(mp.nint(1/mp.tanh(abs(observed[w]))**2)))
        assert sorted(recovered)==factors
    else:
        assert patterns[0]==patterns[1] and patterns[0] and signed[factors[0]]==-signed[factors[1]]
    return {'b':b,'u':us,'patterns':patterns,'chi_b':signed,'collision':collision,
            'coefficients':[mp.nstr(x,15) for x in observed],'error':mp.nstr(max(errors),6),
            'decoded_uncollided':sorted(recovered)}

def main():
    records=[]
    for n in (9,77,125,315):
        factors=primes(n)
        units=[r for r in range(1,n) if gcd(r,n)==1]
        # The full-unit comparison includes a direct product-vs-log check.
        full_errors = []
        for r in units:
            rr = mp.fsum(mp.log(1-mp.mpf(1)/p)/2 + legendre(r,p)*mp.atanh(1/mp.sqrt(p)) for p in factors)
            full_errors.append(abs(mp.log(f_value(r,factors))-rr))
        assert max(full_errors)<mp.mpf('1e-65')
        cubes=[walsh(n,units,factors,False,shift) for shift in ('none','shift')]
        if n in (77,315):
            cubes.append(walsh(n,units,factors,True,'shift'))
        records.append({'N':n,'unit_count':len(units),'full_logs_max_error':mp.nstr(max(full_errors),6),
                        'cubes':cubes,'exact_second_moments':exact_rms(n,units,factors),
                        'prefixes':[arithmetic_prefix(n,k,factors,units) for k in ((1,2) if n==9 else (1,))]})
    print(json.dumps(records,indent=2,sort_keys=True))

if __name__=='__main__':
    main()
