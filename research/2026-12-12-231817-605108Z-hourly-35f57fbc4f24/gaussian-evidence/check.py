"""Known-field forward grades for the one-ordinate receiver."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, lcm, prod
from random import Random
import json

from flint import arb, ctx, fmpz

PAIRS = [(5, 7), (7, 11), (11, 13), (17, 19)]
LARGE = (664613997892457936451903530140184963,
         996920996838686904677855295210326351)


def recover(n, answer):
    if answer <= 0:
        return None
    candidate = round(Fraction(16*n**4, 1)/answer)
    r = isqrt(candidate+1)
    if 1 < r < n and r*r == candidate+1 and n % r == 0:
        return r
    return None


def mul(x, y, a, n):
    return ((x[0]*y[0] + a*x[1]*y[1]) % n,
            (x[0]*y[1] + x[1]*y[0]) % n)


def check_small(p, q, rng):
    n = p*q
    period = lcm(p*p-1, q*q-1)
    counts = Counter()
    for _ in range(24):
        while True:
            a = rng.randrange(n)
            if fmpz(a).jacobi(n) == -1:
                break
        # Native information first enters when grading the public panel.
        lp, lq = (pow(a, (r-1)//2, r) for r in (p, q))
        assert (lp == 1) != (lq == 1)
        inert = p if lp != 1 else q
        while True:
            centers = [(rng.randrange(n), rng.randrange(n)) for _ in range(2)]
            rows = [((x+i) % n, y) for x,y in centers for i in range(3)]
            if all(gcd(n,x*x-a*y*y)==1 for x,y in rows):
                break
            counts["discarded_nonunit_banks"] += 1
        powers = [(1,0)]*len(rows)
        hits = []
        for k in range(period):
            g=n
            for (x,y),(u,v) in zip(rows,powers):
                g=gcd(g,u-x,v+y)
            hits.append(g > 1)
            powers=[mul(power,row,a,n) for power,row in zip(powers,rows)]
        assert powers==[(1,0)]*len(rows)
        exact=all(yes == ((k-inert)%(inert*inert-1)==0)
                  for k,yes in enumerate(hits))
        counts["exact_progression" if exact else "different_progression"] += 1
        counts["classified_exponents"] += period
        sigma=16*n**4
        # Each occupied class's tail is at most 2*t*exp(-pi*t²)/(1-exp(-pi*t²))
        # for t=sigma/period. For t>=4, this is <=4*t*2^(-3*t²).
        # The following integer lower bound dominates the product over the classes.
        t=sigma//period
        assert t>=4 and 3*t*t > (32*sigma).bit_length()+2
        main=Fraction(sigma*sum(hits),period)
        for error in (-Fraction(9,8), Fraction(9,8)):
            result=recover(n,main+error)
            if exact:
                assert result==inert
            counts[("exact_" if exact else "other_")+
                   ("verified_endpoint" if result else "rejected_endpoint")] += 1
    return dict(sorted(counts.items()))


def theta_checks():
    ctx.prec=160
    trials=0
    negative_terms=0
    epsilon=arb(2)**-120
    for p,q in PAIRS:
        for r in [p,q]:
            m=r*r-1
            offset=arb(r)/m
            for en,ed in [(1,2),(1,1),(2,1),(4,1)]:
                t=arb(en)/ed
                direct=arb(0)
                for j in range(-50,51):
                    direct+=(-arb.pi()*((offset+j)/t)**2).exp()
                    negative_terms+=int(r+j*m < 0)
                dual=t*(1+2*sum((-(arb.pi()*(t*h)**2)).exp()*
                                (2*h*offset).cos_pi() for h in range(1,51)))
                # At the largest respective width, the first omitted direct
                # or dual exponent has absolute scaled argument >=12.5.
                # Successive terms fall by at least a factor of 2.
                assert (direct-dual).abs_upper()<epsilon
                trials+=1
    return dict(direct_dual_pairs=trials,negative_summands=negative_terms,
                arithmetic="160-bit Arb plus two tails below 2^-120")


def choose_masks():
    primes=(5,7,11)
    n=5*5*7*11
    populations=Counter()
    for a in range(n):
        if gcd(a,n)==1:
            mask=sum(1<<i for i,p in enumerate(primes) if pow(a,(p-1)//2,p)!=1)
            populations[mask]+=1
    assert len(populations)==8 and len(set(populations.values()))==1
    out=[]
    for h in (1,2,3):
        one=0
        incorrect=0
        for masks in product(range(8),repeat=h):
            common=7
            for v in masks:
                common &=v
            one+=int(common.bit_count()==1)
            incorrect+=int(all(masks) and common==0)
        prob=Fraction(1,2**h)
        assert Fraction(one,8**h)==3*prob*(1-prob)**2
        out.append(dict(banks=h,records=8**h,one_common_site=one,
                        each_nonempty_no_common=incorrect))
    return dict(n=n,units=sum(populations.values()),per_sign_vector=populations[0],
                tests=out)


def main():
    rng=Random(1212571)
    small={str(p*q):check_small(p,q,rng) for p,q in PAIRS}
    n=prod(LARGE)
    sigma=16*n**4
    large=[]
    for r in LARGE:
        m=r*r-1
        center=Fraction(sigma,m)
        bounds=[recover(n,center+error) for error in (-Fraction(9,8),Fraction(9,8))]
        assert bounds==[r,r]
        given=round(center)
        assert recover(n,given)==r
        large.append(dict(returned=str(r),reported_bits=given.bit_length(),
                          wide_endpoint_agreement=True))
    print(json.dumps(dict(small=small,theta=theta_checks(),
                          large=dict(input_bits=n.bit_length(),grades=large),
                          multisite=choose_masks()),indent=2,sort_keys=True))


if __name__=="__main__":
    main()
