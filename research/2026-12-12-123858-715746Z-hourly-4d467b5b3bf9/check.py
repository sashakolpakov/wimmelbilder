"""Direct known-factor controls, without using the auxiliary rank for the energy oracle."""
import argparse
import json
from bisect import bisect_left, bisect_right
from math import gcd, isqrt, prod
from random import Random
from fractions import Fraction

from flint import fmpz
from ranked_pad import DivisorRank, make_primes


def pad(k,s):
    primes,trials = make_primes(k,Random(3601212+k))
    return DivisorRank(primes,s), trials


def products(primes):
    result=[1]
    for p in primes:
        result += [d*p for d in result]
    return result


def small(k,s):
    r,trials=pad(k,s)
    all_divisors=sorted(a*3**e for a in products(r.primes) for e in range(r.exponent+1))
    assert len(all_divisors)==r.total==len(set(all_divisors))
    rng=Random(1402+k+s)
    cutoffs=[0,r.value]
    for _ in range(1024):
        cutoffs.append(rng.choice(all_divisors)+rng.choice([-1,0,1]))
    for x in cutoffs:
        assert r.rank(x)==bisect_right(all_divisors,x)
    return dict(k=k,S=s,divisors=r.total,comparisons=len(cutoffs),trials=trials,
                primes=[str(p) for p in r.primes])


def large():
    r,trials=pad(24,10007)
    rng=Random(63512)
    for _ in range(128):
        x=rng.randrange(1,1<<rng.randint(1,r.value.bit_length()-1))
        assert r.rank(x)+r.rank((r.value-1)//x)==r.total
    assert 2*r.rank(isqrt(r.value))==r.rank(r.value)==r.total
    return dict(k=r.k,S=10007,divisors=r.total,reciprocal_cutoffs=128,central_rank=r.total//2,
                bits=r.value.bit_length(),trials=trials)


def native_divisors(factors, power):
    out=[1]
    for p,e in factors:
        out=[d*p**a for d in out for a in range(power*e+1)]
    return out


def run(fixture, factors, power):
    assert all(fmpz(p).is_prime() for p,_ in factors)
    n=prod(p**e for p,e in factors)
    k=0
    while 4*(k+1)*(32*(k+1)+50)<=n.bit_length()-1:
        k+=1
    assert k>=3
    S=1
    while 3**S<3*n:
        S+=2
    r,_=pad(k,S)
    if (d:=gcd(n,r.value))!=1:
        assert 1<d<n
        return dict(fixture=fixture,k=k,n_bits=n.bit_length(),gcd_exit=str(d))
    w=n**power*r.value
    denominator=4**(k-1)
    J=isqrt(w*(denominator+1)//denominator)
    cap=isqrt(w)
    floor=J-isqrt(J*J-w)
    assert J*J<2*w and (power==1 or floor>r.value)
    powers=[3**e for e in range(r.exponent+1)]
    all_j,good=[],[]
    for z in native_divisors(factors,power):
        for subset in products(r.primes):
            other=z*subset
            a=bisect_left(powers,(floor+other-1)//other)
            b=bisect_right(powers,cap//other)
            for threes in powers[a:b]:
                d=other*threes
                e=w//d
                assert d<e and d*e==w
                j=(d+e)//2
                assert j<=J
                all_j.append(j)
                if 1<gcd(d,n)<n or 1<gcd(e,n)<n:
                    good.append(j)
    all_j.sort()
    good.sort()
    assert good and len(set(all_j))==len(all_j)
    endpoints={0,J}
    for j in all_j:
        endpoints.update([j-1,j])
    def bad(j):
        if power==2:
            return r.pairs(j//n)
        if j*j<w:
            return 0
        h=isqrt(j*j-w)
        return r.rank(j+h)-r.rank(j-h-1)
    for j in endpoints:
        assert bisect_right(all_j,j)-bad(j)==bisect_right(good,j)
    calls=0
    def energy(mod,j):
        nonlocal calls
        assert mod==w and mod*denominator<=j*j*denominator<=mod*(denominator+1)
        calls+=1
        return 1+4*j-8*bisect_right(all_j,j)+(1 if calls%2 else -1)
    def only_main(j):
        if j*j<w:
            return 0
        c=round(Fraction(1+4*j-energy(w,j),8))
        return c-bad(j)
    assert only_main(J)>0
    lo,hi=0,J
    while hi-lo>1:
        mid=(lo+hi)//2
        if only_main(mid)>0:
            hi=mid
        else:
            lo=mid
    assert hi==good[0]
    h=isqrt(hi*hi-w)
    assert h*h==hi*hi-w
    split=next(d for d in (gcd(hi-h,n),gcd(hi+h,n)) if 1<d<n)
    return dict(fixture=fixture,k=k,n_bits=n.bit_length(),w_bits=w.bit_length(),
                auxiliary_divisors=r.total,all_pairs=len(all_j),revealing=len(good),
                endpoints=len(endpoints),main_calls=calls,auxiliary_energy_calls=0,
                verified_factor=str(split))


def main(power):
    m=lambda e:2**e-1
    p,*_=make_primes(3,Random(3601215))[0]
    cases=[("M521*M1279",[(m(521),1),(m(1279),1)]),
           ("M1279*M2203",[(m(1279),1),(m(2203),1)]),
           ("M607^3",[(m(607),3)]),
           ("M521^2*M607^2",[(m(521),2),(m(607),2)]),
           ("pad-prime*M2203",[(p,1),(m(2203),1)])]
    rows=[run(name,fac,power) for name,fac in cases]
    if power==1:
        return dict(native_power=power,receiver=rows)
    return dict(small=[small(k,s) for k in (3,4,5) for s in (1,11)],
                large=large(),receiver=rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--single-power", action="store_true")
    args=parser.parse_args()
    print(json.dumps(main(1 if args.single_power else 2),sort_keys=True,indent=2))
