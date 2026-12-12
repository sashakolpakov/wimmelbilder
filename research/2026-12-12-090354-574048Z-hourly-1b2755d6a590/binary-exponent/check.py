"""Independent exact modulus and field counts for the four declared exponents."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, lcm, prod
import json

DEGREES = (1, 2, 6, 2**127 - 1)
H = 128


def is_prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n) + 1))


def chi(a, p):
    if a % p == 0:
        return 0
    return 1 if pow(a % p, (p - 1) // 2, p) == 1 else -1


def gcd_pattern(a, n):
    return tuple(gcd(pow(a, d, n) - 1, n) for d in DEGREES)


def ring_histogram(n, primes):
    literal, collapsed = Counter(), Counter()
    named_patterns = [gcd_pattern(a, n) for a in range(n)]
    # Both outputs 1 and 4 have positive local sign.
    weights = [prod(1 + chi(y, p) for p in primes) for y in range(n)]
    for u in range(1, n):
        if gcd(u, n) != 1:
            continue
        x, y = u, u*u % n
        for a, b in product(range(n), repeat=2):
            v1, v2 = (x*(x+a)+b) % n, (y*(y+a)+b) % n
            literal[named_patterns[(v1-v2) % n]] += weights[v1] * weights[v2]
        g = gcd(x-y, n)
        # Delta=(x-y)(x+y+a), with exactly g linear terms per allowed delta.
        # The constant coefficient then translates both evaluations together.
        for delta in range(0, n, g):
            correlation = prod(F(2*p-1 if delta % p == 0 else p-1, p) for p in primes)
            count = g*n*correlation
            assert count.denominator == 1
            collapsed[named_patterns[delta]] += count.numerator
    assert literal == collapsed
    return literal


def root_census(p, exponents):
    rs = [{a for a in range(1,p) if pow(a, d, p) == 1} for d in exponents]
    gs = [gcd(d, p-1) for d in exponents]
    assert list(map(len,rs)) == gs
    roots = set.union(*rs)
    values = [1+chi(z,p) for z in range(p)]
    for delta in roots:
        assert sum(values[z]*values[(z-delta) % p] for z in range(p)) == p-1
    # U=1 contributes no such root; all other field parents have two singleton sites.
    theta = F((p-2)*len(roots), p*(p+1))
    all_fail = F(1)
    B = 4*len(exponents)*H
    big = lcm(*range(1,B+1))
    for d,g in zip(exponents,gs):
        all_fail *= (1-F(g,p-1))**H * (1-F(gcd(d*big,p-1),p-1))
    h = 1-all_fail
    field_bound = 2*sum((F(g,p-1) for g in gs), F(0))
    assert theta <= field_bound and theta <= h
    if h < 1:
        assert all((p-1)//g > B for g in gs)
        assert h >= H*field_bound/4 and theta/h <= F(1,8)
    return theta, {"root_counts":gs, "union_size":len(roots), "theta":str(theta),
                   "certain_ticket":h==1, "ticket_probability_floor_ppm":int(h*10**6),
                   "theta_over_ticket_ceiling_ppm":-int((-theta*10**6)//h)}


def main():
    safe_q = 2049
    while not (is_prime(safe_q) and is_prime(2*safe_q+1)):
        safe_q += 1
    safe_p = 2*safe_q+1
    field = {(p, ds):root_census(p,ds) for p in (5,7,safe_p)
             for ds in [(d,) for d in DEGREES]+[DEGREES]}
    assert all(field[safe_p,ds][1]['certain_ticket'] is False
               for ds in [(d,) for d in DEGREES]+[DEGREES])
    rings = {}
    for n, qs in [(25,(25,)),(35,(5,7))]:
        ps = tuple(next(p for p in (5,7) if q%p==0) for q in qs)
        hist=ring_histogram(n,ps)
        total=sum(hist.values())
        locals_=[ring_histogram(q,(p,)) for q,p in zip(qs,ps)]
        crt=Counter()
        for mix in product(*(list(row.items()) for row in locals_)):
            key=tuple(prod(key[i] for key,_ in mix) for i in range(len(DEGREES)))
            crt[key]+=prod(v for _,v in mix)
        assert crt==hist
        exact={key:F(v,total) for key,v in hist.items() if v}
        for p in ps:
            for i,d in enumerate(DEGREES):
                assert sum(w for key,w in exact.items() if key[i]%p==0)==field[p,(d,)][0]
            assert sum(w for key,w in exact.items() if any(x%p==0 for x in key))==field[p,DEGREES][0]
        intermediate=sum(w for key,w in exact.items() if 5 in key) if n==25 else None
        if n==25:
            assert intermediate>0
        rings[n]={"base_states":n*n*sum(gcd(u,n)==1 for u in range(1,n)),
                  "histogram":{','.join(map(str,key)):str(w) for key,w in sorted(exact.items())},
                  "any_intermediate_valuation":str(intermediate) if intermediate is not None else None}
    return {'exponents':list(DEGREES),'safe_prime':safe_p, 'half_safe_prime':safe_q,
            'fields':{f'{p};'+','.join(map(str,ds)):val[1] for (p,ds),val in field.items()},
            'rings':rings}


if __name__=='__main__':
    print(json.dumps(main(),sort_keys=True,indent=2))
