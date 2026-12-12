from fractions import Fraction as F
from math import gcd, prod
from collections import defaultdict
import json


def factors(n):
    out = {}
    d = 2
    while d*d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0)+1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0)+1
    return out


def prime(n):
    return n > 1 and factors(n) == {n: 1}


def L(n):
    return (2*n-1).bit_length()


def kappa(z, p):
    z %= p
    return 1 if not z else (2 if pow(z, (p-1)//2, p) == 1 else 0)


def field_parent(p, h, u):
    v = F(2*p-1, p)**h
    return (v if u == 1 else F(1))/(v+p-2)


def field_coeff(p, u, a, b):
    z1 = (u*u+a*u+b) % p
    z2 = (u**4+a*u*u+b) % p
    if u == 1:
        return F(kappa(z1,p)**2, p*(2*p-1))
    return F(kappa(z1,p)*kappa(z2,p), p*p)


def local_collision(p, h):
    v = F(2*p-1,p)**h
    delta = F(2*p-1,p*p)
    return (v+(p-2)*delta)/(v+p-2)


def fs(q):
    return str(q.numerator) if q.denominator == 1 else f'{q.numerator}/{q.denominator}'


def law(n):
    fac = factors(n)
    rad = prod(fac)
    units = [u for u in range(n) if gcd(u,n)==1]
    rows = {}
    conditional_checks = 0
    pairs = [(a,b) for a in range(n) for b in range(n)]
    for u in units:
        row = []
        for a,b in pairs:
            z1,z2 = (u*u+a*u+b)%n,(u**4+a*u*u+b)%n
            w = prod(kappa(z1,p)*kappa(z2,p) for p in fac)
            row.append(w)
        K = sum(row)
        expectedK = n*n*prod(F(2*p-1,p) if u%p==1 else F(1) for p in fac)
        assert K == expectedK
        for (a,b),w in zip(pairs,row):
            predicted = prod(field_coeff(p,u%p,a%p,b%p) for p in fac)/((n//rad)**2)
            assert F(w,K) == predicted
            conditional_checks += 1
        rows[u] = (row,K)
    records = []
    marginal_checks = 0
    for h in (1,2,3,L(n),2*L(n)):
        Z = sum(K**h for row,K in rows.values())
        col = [0]*(n*n)
        collision = 0
        for u,(row,K) in rows.items():
            parent = F(K**h,Z)
            expected = prod(field_parent(p,h,u%p)/p**(e-1) for p,e in fac.items())
            assert parent == expected
            multiplier = K**(h-1)
            for j,((a,b),w) in enumerate(zip(pairs,row)):
                col[j] += w*multiplier
                z1,z2 = (u*u+a*u+b)%n,(u**4+a*u*u+b)%n
                if (z1-z2)%rad == 0:
                    collision += w*multiplier
        field_marg = {}
        for p in fac:
            field_marg[p] = {(a,b):sum((field_parent(p,h,u)*field_coeff(p,u,a,b) for u in range(1,p)),F(0))
                             for a in range(p) for b in range(p)}
        for (a,b),w in zip(pairs,col):
            expected = prod(field_marg[p][a%p,b%p] for p in fac)/((n//rad)**2)
            assert F(w,Z) == expected
            marginal_checks += 1
        predicted_collision = prod(local_collision(p,h) for p in fac)
        assert F(collision,Z) == predicted_collision
        collapse = sum((F(K**h,Z) for u,(row,K) in rows.items() if (u-1)%rad==0),F(0))
        records.append(dict(h=h,collision=fs(predicted_collision),all_field_parents_one=fs(collapse)))
    radical = None
    if any(e>1 for e in fac.values()):
        coll_units = [u for u in units if (u-1)%rad==0]
        gd = defaultdict(F)
        for u in coll_units:
            gd[gcd(u-1,n)] += F(1,len(coll_units))
        state = {n:F(1)}
        successes = []
        for j in range(1,4):
            nxt = defaultdict(F)
            for old,prob in state.items():
                for g,weight in gd.items():
                    nxt[gcd(old,g)] += prob*weight
            state = dict(nxt)
            expected = prod(1-F(1,p**j) for p,e in fac.items() if e>1)
            assert state.get(rad,F(0)) == expected
            successes.append(fs(expected))
        h = 16*L(n)
        Z = sum(K**h for row,K in rows.values())
        uncond = defaultdict(F)
        collapsed = F(0)
        for u,(row,K) in rows.items():
            weight = F(K**h,Z)
            uncond[gcd(u-1,n)] += weight
            if (u-1)%rad==0:
                collapsed += weight
        tv = sum((abs(uncond[g]-gd[g]) for g in set(uncond)|set(gd)),F(0))/2
        assert tv <= 1-collapsed
        radical = dict(radical=rad,conditional_gcd={str(g):fs(w) for g,w in sorted(gd.items())},
                       radical_probability_by_draw_count=successes,high_count=h,
                       noncollapse=float(1-collapsed),gcd_total_variation=float(tv))
    return dict(n=n,parent_coefficient_pairs=conditional_checks,coefficient_marginal_checks=marginal_checks,
                heights=records,radical=radical)


def band_candidates(n,S,small):
    rem = n
    candidates = []
    for p in small:
        assert prime(p)
        if rem%p == 0:
            candidates.append(p)
            while rem%p == 0:
                rem //= p
    if prime(rem):
        candidates.append(rem)
    return {p for p in candidates if n%p==0 and S<=n//p<2*S}


def bands():
    allprimes = [p for p in range(2,1025) if prime(p)]
    checked = incomplete = misses = 0
    for n in range(3,512,2):
        truth = factors(n)
        S = 1
        while S<=2*n:
            small = [p for p in allprimes if p<=2*S and n%p==0]
            wanted = {p for p in truth if S<=n//p<2*S}
            assert band_candidates(n,S,small) == wanted
            selected = small[::2]
            got = band_candidates(n,S,selected)
            assert got <= wanted and all(prime(p) for p in got)
            misses += len(wanted-got)
            checked += 1
            incomplete += 1
            S *= 2
    assert misses>0
    return dict(complete_bands=checked,incomplete_bands=incomplete,allowed_missing_primes=misses)


if __name__=='__main__':
    print(json.dumps(dict(laws=[law(n) for n in (9,15,25,45)],complement_bands=bands()),indent=2,sort_keys=True))
