"""Independent small-ring likelihood sums and executable reference checks."""
from collections import Counter
from dataclasses import asdict
from fractions import Fraction as R
from itertools import product
from math import factorial, gcd, prod
import json
import random
from unittest.mock import patch
from flint import fmpz

import canonical_quadratic_sampler as sampler


def field_site(x,p):
    if x % p == 0:
        return 1
    return 2 if pow(x,(p-1)//2,p)==1 else 0


def field_powers(n, primes):
    result = {}
    for p in primes:
        m = n
        power = 1
        while m%p == 0:
            power *= p
            m //= p
        result[p] = power
    assert prod(result.values()) == n
    return result


def event_vector(n,u,a,b,base,powers):
    val1=(u*u+a*u+b)%n
    v=u*u%n
    val2=(v*v+a*v+b)%n
    return (u==1, u%base!=1, (1+a+b)%base==0, (a%base==1 and b%base==0),
            all((val1-val2)%p==0 for p in powers),
            a%powers[base]<base)


def original_law(n,primes):
    h=(2*n-1).bit_length()
    scores=[prod(field_site(v,p) for p in primes) for v in range(n)]
    powers=field_powers(n,primes)
    totals=[0]*6
    mass=0
    for u in range(1,n):
        if gcd(u,n)!=1:
            continue
        v=u*u%n
        local_mass=0
        local=[0]*6
        for a,b in product(range(n),repeat=2):
            w=scores[(u*u+a*u+b)%n]*scores[(v*v+a*v+b)%n]
            if w:
                local_mass+=w
                for j,flag in enumerate(event_vector(n,u,a,b,primes[0],powers)):
                    local[j]+=w*flag
        rest=local_mass**(h-1)
        mass+=local_mass*rest
        for j,a in enumerate(local):
            totals[j]+=rest*a
    return [R(t,mass) for t in totals]


def check_masks(draw,powers):
    n=draw.n
    u,v=draw.addresses
    assert gcd(u,n)==1 and v==u*u%n and 0<=u<n
    assert draw.noncoincident_primes==tuple(p for p in sorted(powers) if u%p!=1)
    for (a,b),mask in zip(draw.coefficients,draw.agreement_masks,strict=True):
        assert 0<=a<n and 0<=b<n
        diff=(u*u+a*u+b)-(v*v+a*v+b)
        assert mask==prod(pe for p,pe in powers.items() if diff%p==0)
    assert draw.first_collision==(draw.agreement_masks[0]==n)


def sampled(n,bases,draws=640):
    powers=field_powers(n,bases)
    law=original_law(n,bases)
    scores=[0]*len(law)
    for ix in range(draws):
        seed=202612120000+n*1000+ix
        args=dict(radical=prod(bases),rng=random.Random(seed))
        draw=sampler.sample(n,**args)
        assert len(draw.coefficients) == (2*n-1).bit_length()
        check_masks(draw,powers)
        for j,flag in enumerate(event_vector(n,draw.parent,*draw.coefficients[0],bases[0],powers)):
            scores[j]+=flag
        if ix<12:
            blind=sampler.sample(n,rng=random.Random(seed))
            assert blind.parent is None and blind.addresses is None
            assert (blind.coefficients,blind.agreement_masks,blind.noncoincident_primes)==(
                draw.coefficients,draw.agreement_masks,draw.noncoincident_primes)
    errors=[abs(R(count,draws)-q) for count,q in zip(scores,law)]
    assert max(errors) < R(3,40)
    return dict(n=n,draws=draws,exact=[str(q) for q in law],counts=scores,
                max_absolute_error=float(max(errors)))


def controls():
    for j in range(16):
        proposal=R(1,2**(j+1))
        assert proposal*R(2**j,2*factorial(j)) == R(1,4*factorial(j))
        for S in (1,2,8,64):
            d=R(1,2*S)
            assert proposal*S*d*(2*d)**j/(j+1)==R(S,2)*d**(j+1)/(j+1)
    class Zeros:
        def randrange(self,stop):
            return 0
    with patch.object(sampler,"_poisson_one",return_value=1), \
         patch.object(sampler,"_geometric",return_value=0), \
         patch.object(sampler,"_coin",side_effect=[True,False]) as c:
        assert sampler._thinned_addresses(1,lambda i:R(1,4),Zeros())=={1}
        assert c.call_count==2
    for accepted in (set(),{3},{5},{3,5}):
        with patch.object(sampler,"_thinned_addresses",return_value=accepted):
            for seed in range(36):
                a,b=sampler._coincident_coefficients(45,random.Random(seed),lambda p:True)
                assert {p for p in (3,5) if (1+a+b)%p==0}==accepted
    checked=0
    class Specified:
        def __init__(self,values):
            self.values=iter(values)
        def randrange(self,m):
            value=next(self.values)
            assert 0<=value<m
            return value
    for u in range(2,5):
        v=u*u%5
        higher=Counter()
        for y,z,ahi,bhi in product(range(5),repeat=4):
            a,b,same=sampler._distinct_coefficients(5,25,u,Specified((y,z,ahi,bhi)))
            assert (u*u+a*u+b-y*y)%5==0 and (v*v+a*v+b-z*z)%5==0
            assert same==(y*y%5==z*z%5)
            higher[a//5,b//5]+=1
            checked+=1
        assert len(higher)==25 and len(set(higher.values()))==1
    for n,rad,sf in ((1,None,False),(10,None,False),(45,0,False),(45,5,False),(45,15,True)):
        try:
            sampler.sample(n,radical=rad,squarefree=sf,rng=random.Random(1))
        except ValueError:
            continue
        raise AssertionError((n,rad,sf))
    return dict(geometric_terms=16,interpolations=checked,forced_zero_masks=4,
                invalid_inputs=5)


def moderate():
    ps=(10007,10009)
    if not all(fmpz(p).is_prime() for p in ps):
        return {"skipped":"nonprime fixture"}
    n=prod(ps)
    named=0
    first=None
    for j in range(10):
        d=sampler.sample(n,squarefree=True,rng=random.Random(20261212+j))
        check_masks(d,dict(zip(ps,ps)))
        named+=len(d.noncoincident_primes)
        if j==0:
            first=asdict(d)
            first.update(addresses=d.addresses,first_collision=d.first_collision)
    return dict(n=n,draws=10,named_prime_occurrences=named,first=first)


if __name__=="__main__":
    cases=[(9,[3]),(15,[3,5]),(25,[5]),(45,[3,5]),(77,[7,11])]
    print(json.dumps(dict(controls=controls(),cases=[sampled(n,ps) for n,ps in cases],
                          moderate=moderate()),sort_keys=True,indent=2))
