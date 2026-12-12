"""Exact finite checks for zero masses under their own reweighting of target units."""
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
import json

import sympy as sp


def local_sign(x, p):
    return 1 if pow(x, (p-1)//2, p) == 1 else -1


def verify(n):
    exponents = sp.factorint(n)
    primes = tuple(exponents)
    tau = prod(e+1 for e in exponents.values())
    units = [b for b in range(1,n) if gcd(b,n) == 1]
    masses = {}
    for b in units:
        factors = []
        for p,e in exponents.items():
            # Count the weighted coincident local evaluations for the two
            # targets, and independently average the observation normalizer.
            s = local_sign(b,p)
            pair = sum((1+(local_sign(x,p) if x else 0))
                       *(1+s*(local_sign(x,p) if x else 0)) for x in range(p))
            normalizer = F(pair,p)+p-2
            factors.append(F(e+1,p**e)*F(pair,p)*(p-1)/normalizer)
        masses[b] = prod(factors)
    total = sum(masses.values())
    counts = {}
    r = {p:F(p+1,(2*p-1)*(p-1)) for p in primes}
    def label(b):
        return tuple(p for p in primes if local_sign(b,p) == -1)
    for b in units:
        tag=label(b)
        counts[tag]=counts.get(tag,0)+masses[b]/total
        assert masses[b]/masses[1] == prod(r[p] for p in tag)
        assert not tag or masses[b]/masses[1] <= F(2,5)
    classcount = 2**len(primes)
    backward = 0
    for flags in product((False,True),repeat=len(primes)):
        tag = tuple(p for p,hit in zip(primes,flags) if hit)
        chance = prod((r[p] if p in tag else 1)/(1+r[p]) for p in primes)
        assert counts[tag] == chance
        assert chance >= 1/F(classcount*prod(primes))
        assert 1/(classcount*chance) <= prod(primes)
        backward += 1/F(classcount**2*chance)
    assert counts[()] >= F(1,(1+len(primes))**2)
    assert backward == prod((1+x)*(1+1/x)/4 for x in r.values())
    average = sum(max(tag, default=0)*chance for tag,chance in counts.items())
    assert average <= len(primes)
    w=prod(F(2*p-1,p+1) for p in primes)
    assert masses[1]*n/tau == w
    row={'n':n,'targets':len(units),'classes':len(counts),'backward_second':str(backward),'mean_last_scan':str(average)}
    if len(primes)==2:
        # Treat exponent pairs as unknown; reduce the supplied square-target
        # mass at n^2 to a candidate rational and verify integer factors at n.
        squared_mass=F(prod(2*e+1 for e in exponents.values()),n*n)*w
        x=sp.Symbol('x')
        recovered=set()
        for e in range(1,n.bit_length()+1):
            for f in range(1,n.bit_length()+1):
                a=squared_mass*n*n/((2*e+1)*(2*f+1))
                if not 1 < a < 4: continue
                u,v=a.numerator,a.denominator
                pol=sp.Poly(x**e*((2*v+u)*x+(u-v))**f-n*((4*v-u)*x-(2*v+u))**f,x)
                for g in pol.ground_roots():
                    if g>1 and n%g==0 and sp.isprime(g):
                        recovered.add(int(g))
        assert recovered==set(primes)
        row['two_base_recovery']=sorted(recovered)
    if n in (15,35,77,143):
        beta=1-counts[()]
        h=1-F(1,classcount)
        assert h/beta > 0 and h**2/beta <= backward
        row['rarity_weighted_Haar_nonempty_second']=str(h**2/beta)
    return row


def triple(primes):
    n=prod(primes); u,v=prod(F(2*p-1,p+1) for p in primes).as_integer_ratio()
    g=prod(p+1 for p in primes)//v
    assert (u+4*v)*g==12*n+6*sum(primes)+3
    assert v >= F(min(primes)+1,36)
    # Scan the public cube-root balance band with ratio at most two.
    low=sp.integer_nthroot(n,3)[0]//2
    high=2*(sp.integer_nthroot(n,3)[0]+1)
    guesses=[]
    x=sp.Symbol('x')
    for a in range(max(1,(12*n+18*low+3)//(u+4*v)),2+(12*n+18*high+3)//(u+4*v)):
        ec,rem=divmod((u+4*v)*a-12*n-3,6)
        if rem: continue
        eb=a*v-n-ec-1
        roots=sp.Poly(x**3-ec*x*x+eb*x-n,x).ground_roots()
        if len(roots)==3 and all(t>1 and n%t==0 for t in roots):
            guesses.append(sorted(map(int,roots)))
    assert list(primes) in guesses
    return {'n':n,'reduced_denominator':v,'cancelled_gcd':g,'verified':guesses}


if __name__=='__main__':
    out={'fixtures':[verify(n) for n in (9,15,25,27,35,45,63,77,105,143,175,225,231)],'triples':[triple(s) for s in ((5,7,11),(11,13,17))]}
    print(json.dumps(out,indent=2,sort_keys=True))
