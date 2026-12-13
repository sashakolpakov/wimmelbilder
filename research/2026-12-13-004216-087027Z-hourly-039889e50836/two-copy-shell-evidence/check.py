"""Exact finite controls and an unfactored-input sampler for one squared-gcd law."""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
from random import Random
import json


def trial_factors(m):
    """Trial all integers until the residual is one, including a final prime."""
    found = {}
    candidate = 2
    while m > 1:
        while m % candidate == 0:
            found[candidate] = found.get(candidate, 0) + 1
            m //= candidate
        candidate += 1
    return found


def sample(n, a, rng):
    gate = gcd(rng.randrange(n), n)
    d = 1
    for p in trial_factors(gate):
        power = 1
        while n % (power*p) == 0:
            power *= p
        # theta=(power-1)/((p+1)*power-1); proposal probability 1/p.
        if rng.randrange((p+1)*power-1) >= p*(power-1):
            continue
        # Local positive weights times p*power are (p-1)*power/p^j.
        ticket = rng.randrange(power-1)
        pj = p
        while ticket >= (p-1)*(power//pj):
            ticket -= (p-1)*(power//pj)
            pj *= p
        d *= pj
    if d == 1:
        return a % n, gate
    while True:
        unit = rng.randrange(d)
        if gcd(unit, d) == 1:
            return (a+(n//d)*unit) % n, gate


def mode(n, s):
    return 4*n-6*s+9 - Fraction(2*(n+1-s)**2, n)


def decode(n, measured):
    # Find first s for which the strictly decreasing polynomial drops below the upper tolerance.
    lo, hi = 2, n
    while lo < hi:
        mid = (lo+hi)//2
        if mode(n, mid) <= measured+1:
            hi = mid
        else:
            lo = mid+1
    assert abs(mode(n,lo)-measured) <= 1
    delta=lo*lo-4*n
    h=isqrt(delta)
    assert h*h == delta
    return (lo-h)//2, (lo+h)//2


sites = bases = semis = large = 0
minimum = Fraction(1)
for n in range(2,321):
    known = trial_factors(n)
    single = [gcd(x,n)**2 for x in range(n)]
    cofactor = Counter()
    for x,w in enumerate(single):
        cofactor[n//gcd(x,n)] += w
    norm = sum(single)
    for d,mass in cofactor.items():
        theory = Fraction(1)
        for p,e in known.items():
            j = 0
            while d % (p**(j+1)) == 0:
                j+=1
            weight = Fraction(p-1,p**(j+1)) if j else Fraction(1)
            local_sum = 1+Fraction(p**e-1,p**(e+1))
            inclusion = Fraction(p**e-1,(p+1)*p**e-1)
            assert p*inclusion <= 1
            assert (1-inclusion)*local_sum==1
            theory *= weight/local_sum
        assert theory == Fraction(mass,norm)
    double = [w*single[(x-1)%n] for x,w in enumerate(single)]
    assert sum(double) == prod(p**e*(1+2*Fraction(p+1,p)*(p**e-1))
                               for p,e in known.items())
    if len(known) >= 2:
        bases += 1
        useful = sum(w for x,w in enumerate(double) if
                     1<gcd(x,n)<n or 1<gcd(x-1,n)<n)
        prob = Fraction(useful,sum(double))
        assert prob > Fraction(2*n*n,4*n*n+n)
        assert Fraction(useful,sum(double)-2*n*n)>1-Fraction(1,2*n+1)
        minimum=min(minimum,prob)
    if len(known)==2 and all(e==1 for e in known.values()) and n%2:
        p,q=sorted(known)
        col=[(p*(x%p==0)-1)*(q*(x%q==0)-1) for x in range(n)]
        assert sum(y*y for y in col) == n*(p-1)*(q-1)
        w=[(c*col[x-1])**2 for x,c in enumerate(col)]
        assert sum(w)==n*(2*p-3)*(2*q-3)
        w[:2]=[0,0]
        for x in range(2,n):
            u,v=gcd(x,n),gcd(x-1,n)
            assert w[x]==((1 if u==1 else 1-u)*(1 if v==1 else 1-v))**2
        obs=Fraction(sum(w),n)
        for err in (Fraction(-7,8),Fraction(7,8)):
            assert decode(n,obs+err)==(p,q)
        semis+=1
    sites+=n

for p,q in [(1000000007,1000000009),(2**31-1,2**61-1)]:
    n=p*q
    E=Fraction(n*(2*p-3)*(2*q-3)-2*((p-1)*(q-1))**2,n)
    for err in (Fraction(-7,8),Fraction(7,8)):
        assert decode(n,E+err)==(p,q)
        large+=1

rng=Random(20261213)
runs=[]
for n in (15,45,77,225,(2**31-1)*(2**61-1)):
    emitted = [sample(n,1,rng) for _ in range(256)]
    assert all(0<=x<n for x,_ in emitted)
    runs.append({"n":n,"draws":len(emitted),"gate_nonunit":sum(g>1 for _,g in emitted),
                 "cofactor_nontrivial":sum(x!=1 for x,_ in emitted)})
print(json.dumps(dict(sites=sites,moduli_with_two_or_more_primes=bases,
                      semiprime_mode_controls=semis,large_graded_decodes=large,
                      least_measured_split=str(minimum),single_draws=runs),indent=2,sort_keys=True))
