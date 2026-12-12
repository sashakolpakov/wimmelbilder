from math import isqrt
from random import Random
from signal import alarm
import json
from check import primes, random_c, panel, grade
from pooled import chi
from quadratic import certified_roots


P = 664613997892457936451903530140184963
Q = 996920996838686904677855295210326351


def direct():
    rg = Random(12121808)
    out = {}
    def check(label,n,arms,cs,r,known):
        alarm(60)
        got = certified_roots(n, arms, cs, r)
        alarm(0)
        assert got['signed_prime_hits'] == grade(n,arms,cs,known,r)
        out[label] = got
    n=P*Q
    arms=primes(16384,96,n)
    cases=[('public_96',[random_c(n,ell,rg) for ell in arms]),
           ('exact_82',panel(n,arms,P,82,rg)), ('short_81',panel(n,arms,P,81,rg)),
           ('reflected_96',panel(n,arms,P,0,rg,True))]
    for label,cs in cases:
        check(label,n,arms,cs,82,[P,Q])
    for label,n,known,planted in [('other_prime',385,[5,7,11],7),('square',121,[11],11)]:
        arms=primes(16384,96,n)
        check(label,n,arms,panel(n,arms,planted,82,rg),82,known)
    n=P*Q
    rg=Random(12121813)
    arms=primes(131072,224,n)
    for label,hits in [('submajority_96',96),('submajority_95',95)]:
        check(label,n,arms,panel(n,arms,P,hits,rg),96,[P,Q])
    check('public_224',n,arms,[random_c(n,ell,rg) for ell in arms],96,[P,Q])
    return out


def source(arms,n,least,count):
    """Fixture only, native factor paid here; output contains only coordinates and OR."""
    rng=Random(12121814)
    distinguished=[(-least+chi(n,ell)*(n//least)) % ell for ell in arms]
    for _ in range(count):
        cs=[random_c(n,ell,rng) for ell in arms]
        yield cs, any(c==d for c,d in zip(cs,distinguished))


def blind(n,arms,records):
    sets=[]
    for ell in arms:
        d=-chi(n,ell)*n
        sets.append({(a + d*pow(a,-1,ell))%ell for a in range(1,ell)})
    negatives=0
    total=0
    for cs,bit in records:
        total+=1
        if not bit:
            negatives+=1
            for pool,c in zip(sets,cs):
                pool.discard(c)
    extra=sum(len(pool)-1 for pool in sets)
    answer=None
    if extra==0:
        h,mod=0,1
        for ell,pool in zip(arms,sets):
            c=next(iter(pool))
            h+=mod*((c*c+2*chi(n,ell)*n-h)*pow(mod,-1,ell)%ell)
            mod*=ell
        if h>=2*n:
            a,b=isqrt(h+2*n),isqrt(h-2*n)
            candidate=(a-b)//2
            if a*a==h+2*n and b*b==h-2*n and (a-b)%2==0 and 1<candidate<n and n%candidate==0:
                answer=[candidate,n//candidate]
    return dict(arms=len(arms), range=[arms[0],arms[-1]], records=total, negatives=negatives,
                extra_coordinates=extra, factors=answer)


if __name__=='__main__':
    native=P*Q
    arms=[]; modulus=1
    for prime in primes(263,100,native):
        arms.append(prime); modulus*=prime
        if modulus>native*native:
            break
    output=dict(quadratic=direct(), pooled_or=blind(native,arms,source(arms,native,P,16000)))
    print(json.dumps(output,sort_keys=True,indent=2))
