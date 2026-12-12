"""Prespecified finite exact-law controls plus seeded implementation smoke.

Run with ordinary Python. No factors are ever passed to sample(). Tiny
factorizations below belong exclusively to the independent reference laws.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, cos, pi
import hashlib
import json
import random

import fejer_aligned_sampler as impl


def weight(x, p):
    if x == 0:
        return 1
    return 2 if pow(x, (p-1)//2, p) == 1 else 0


def literal_local(p, h, plus):
    total = Counter()
    for u in range(1, p):
        rows = []
        for a, b in product(range(p), repeat=2):
            s = (u*u+a*u+b) % p
            z = (u**4+a*u*u+b) % p
            y = (1+a+b) % p
            w = weight(s, p) * (weight(z, p) if plus else 1)
            if w:
                rows.append((s, y, w))
        for bank in product(rows, repeat=h):
            w = 1
            for row in bank:
                w *= row[2]
            total[tuple(v[0] for v in bank), tuple(v[1] for v in bank)] += w
    normalizer = sum(total.values())
    return {key: F(v, normalizer) for key, v in total.items()}


def formula_local(p, h, plus):
    mu = {x: F(weight(x, p), p) for x in range(p) if weight(x, p)}
    nu = {x: F(weight(x, p)**2, 2*p-1) for x in mu}
    alpha = F((2*p-1)**h, (2*p-1)**h + (p-2)*p**h) if plus else F(1, p-1)
    result = defaultdict(F)
    for u in range(1, p):
        parent_mass = alpha if u == 1 else (1-alpha)/(p-2)
        rows = []
        if u == 1:
            for s, prob in (nu if plus else mu).items():
                rows.append((s, s, prob))
        else:
            for s, ps in mu.items():
                if plus:
                    for z, pz in mu.items():
                        y = ((1-u)*(1-u*u) + ((1+u)*s-z)*pow(u, -1, p)) % p
                        rows.append((s, y, ps*pz))
                else:
                    for y in range(p):
                        rows.append((s, y, ps/p))
        for bank in product(rows, repeat=h):
            prob = parent_mass
            for row in bank:
                prob *= row[2]
            result[tuple(v[0] for v in bank), tuple(v[1] for v in bank)] += prob
    return dict(result)


def check_local():
    configurations = entries = posteriors = 0
    for p in (3, 5, 7):
        for h in (1, 2):
            for plus in (False, True):
                actual, formula = literal_local(p, h, plus), formula_local(p, h, plus)
                assert actual == formula
                configurations += 1
                entries += len(actual)
            mu = {x: F(weight(x, p), p) for x in range(p) if weight(x, p)}
            nu = {x: F(weight(x, p)**2, 2*p-1) for x in mu}
            alpha = F((2*p-1)**h, (2*p-1)**h + (p-2)*p**h)
            for values in product(mu, repeat=h):
                yes, no = alpha, 1-alpha
                for s in values:
                    yes *= nu[s]
                    no *= mu[s]
                assert impl._posterior_plus_probability(values, p) == yes/(yes+no)
                posteriors += 1
    return dict(local_configurations=configurations, local_joint_entries=entries,
                posterior_type_checks=posteriors)


def poly_divide(a, b):
    a = list(a)
    quotient = [0]*max(1, len(a)-len(b)+1)
    while len(a) >= len(b):
        j, c = len(a)-len(b), a[-1]
        quotient[j] = c
        for i in range(len(b)):
            a[j+i] -= c*b[i]
        a.pop()
    return quotient, a


@lru_cache(None)
def cyclotomic(n):
    poly = [-1]+[0]*(n-1)+[1]
    for d in range(1, n):
        if n % d == 0:
            poly, rem = poly_divide(poly, cyclotomic(d))
            assert not any(rem)
    return poly


def check_noise():
    points = envelopes = normalizers = 0
    maximum_mass = F(0)
    for n in (3, 5, 9, 15, 21):
        for D in range(1, n+1):
            bands, _, _ = impl._envelope(n, D)
            mass = sum(height*(2*(hi-lo+1)-int(lo == 0)) for lo, hi, height in bands)
            assert mass <= 4
            maximum_mass = max(maximum_mass, mass)
            total_poly = [0]*n
            for e in range(n):
                lo, hi = impl.fejer_bounds(n, D, e, 40)
                assert 0 <= lo <= hi and hi-lo <= F(1, 1 << 40)
                # Independent finite triangular Fourier sum, numerical comparison
                # only; normalization below is an exact cyclotomic computation.
                approx = (D+2*sum((D-k)*cos(2*pi*k*e/n) for k in range(1, D)))/(n*D)
                assert abs(float((lo+hi)/2)-approx) < 2e-13
                radius = min(e, n-e)
                height = next(height for a,b,height in bands if a <= radius <= b)
                assert lo <= height and approx <= float(height)+2e-13
                for k in range(1-D, D):
                    total_poly[k*e % n] += D-abs(k)
                points += 1
            total_poly[0] -= n*D
            assert not any(poly_divide(total_poly, cyclotomic(n))[1])
            envelopes += len(bands)
            normalizers += 1
    progression = boundary = tickets = 0
    for p, q in ((3, 5), (5, 7)):
        n = p*q
        for D in range(1, q+2):
            for a in range(p):
                for z in range(n):
                    coefficients = [0]*n
                    for y in range(a, n, p):
                        for k in range(1-D, D):
                            coefficients[k*(z-y) % n] += D-abs(k)
                    coefficients[0] -= q*D
                    if D > q:
                        for sign in (-1, 1):
                            coefficients[sign*q*(z-a) % n] -= q*(D-q)
                        boundary += 1
                    else:
                        progression += 1
                    assert not any(poly_divide(coefficients, cyclotomic(n))[1])
        count = sum(a%q == 0 or b%q == 0 for a,b in product(range(n), repeat=2))
        assert F(count, n*n)*F(q*q,(2*q-1)*(q-1)) == F(1, q-1)
        tickets += n*n
    return dict(noise_points=points, envelope_bands=envelopes,
                exact_normalizers=normalizers, max_envelope_mass=str(maximum_mass),
                exact_uniform_progressions=progression, first_harmonic_checks=boundary,
                two_ticket_pairs=tickets)


class ScriptedBits:
    def __init__(self, chunks):
        self.chunks = iter(chunks)
    def getrandbits(self, size):
        assert size == 16
        return next(self.chunks)


def check_lazy():
    n, D, e = 15, 3, 1
    envelope = F(D, n)
    low, high = impl.fejer_bounds(n, D, e, 64)
    a, b = low/envelope, high/envelope
    below = max(0, int(a*65536)-2)
    above = min(65535, int(b*65536)+2)
    assert F(below+1,65536) < a < b < F(above,65536)
    assert impl._lazy_accept(n,D,e,envelope,ScriptedBits([below]),"rational")
    assert not impl._lazy_accept(n,D,e,envelope,ScriptedBits([above]),"rational")
    assert impl._lazy_accept(n,D,0,envelope,random.Random(1),"rational")
    assert not impl._lazy_accept(15,3,5,envelope,random.Random(1),"rational")
    for n in (3, 15, 77):
        assert all(impl.fejer_noise(n,n,rng=random.Random(j)) == 0 for j in range(8))
        assert all(0 <= impl.fejer_noise(n,1,rng=random.Random(j)) < n for j in range(8))
    return dict(scripted_lazy_comparisons=4, shortcut_draws=48)


def tag_for(p, q):
    return next(g for g in range(1,p*q) if impl.jacobi(g,p)==1 and impl.jacobi(g,q)==-1)


def check_smoke():
    total = 0
    stats = {}
    digest = hashlib.sha256()
    for p,q in ((3,5),(5,7),(7,11)):
        n, g = p*q, tag_for(p,q)
        for h in (1,2,5):
            for D in (1,2,q):
                for j in range(32):
                    draw = impl.sample(n,g,h,D,rng=random.Random(20261212+10000*n+100*h+10*D+j),stats=stats)
                    assert len(draw.values)==len(draw.reports)==h
                    assert all(0 <= v < n for v in draw.values+draw.reports)
                    assert all(impl.jacobi(v,p) >= 0 and impl.jacobi(v,q) >= 0 for v in draw.values)
                    digest.update(repr(draw).encode())
                    total += 1
    assert stats.get("rare_noise_banks",0) > 0
    assert stats.get("zero_ticket_trial_branches",0) > 0
    # A fixed larger declared public fixture, D=1, uses no noise/gate at all.
    p,q=1009,1013
    fast_stats={}
    impl.sample(p*q,tag_for(p,q),2,1,rng=random.Random(20261212),stats=fast_stats)
    assert fast_stats.get("gcd_tickets")==2 and not fast_stats.get("rare_noise_banks")

    # Descriptive Monte Carlo only: reference comes from literal local priors.
    p,q,h,D=3,5,1,3
    n,g=p*q,tag_for(p,q)
    local_p,local_q=literal_local(p,h,True),literal_local(q,h,False)
    reference=defaultdict(float)
    noise=[float(sum(impl.fejer_bounds(n,D,e,60))/2) for e in range(n)]
    for (sp,yp),wp in local_p.items():
        for (sq,yq),wq in local_q.items():
            s=sp[0]+p*((sq[0]-sp[0])*pow(p,-1,q)%q)
            y=yp[0]+p*((yq[0]-yp[0])*pow(p,-1,q)%q)
            for e,pe in enumerate(noise):
                reference[s,(y+e)%n]+=float(wp*wq)*pe
    rng=random.Random(2026121201)
    observed=Counter()
    draws=3000
    for _ in range(draws):
        value=impl.sample(n,g,h,D,rng=rng)
        observed[value.values[0],value.reports[0]]+=1
    empirical_tv=sum(abs(observed[key]/draws-reference.get(key,0)) for key in set(reference)|set(observed))/2
    assert empirical_tv < 0.15  # Broad smoke bound, not an exactness certificate.
    return dict(seeded_smoke_draws=total, smoke_digest=digest.hexdigest(),
                work_events=stats, larger_D1_tickets=fast_stats["gcd_tickets"],
                empirical_draws=draws, descriptive_joint_tv=round(empirical_tv,8))


def main():
    result={}
    for part in (check_local,check_noise,check_lazy,check_smoke):
        result.update(part())
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
