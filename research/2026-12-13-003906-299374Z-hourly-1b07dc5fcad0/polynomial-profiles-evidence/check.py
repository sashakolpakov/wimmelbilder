"""Exact controls for the polynomial-profile projector. Known primes grade the laws."""
from math import gcd, isqrt
from fractions import Fraction as F
import json


def vec_add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def scale(k, a):
    return tuple(k*x for x in a)


def square(a):
    return sum(x*x for x in a)


def scalar_sums(m):
    return m, m*(m-1)//2, m*(m-1)*(2*m-1)//6


def profile(n):
    # A singleton needle, an AP of even numbers, and the two odd classes mod 4.
    return [(0, 1, 1, (2**70, -2**69), (0, 0)),
            (2, 2, (n-1)//2, (2, -3), (1, 1)),
            (1, 4, (n-2)//4+1, (-2, 4), (1, -1)),
            (3, 4, (n-4)//4+1, (3, 2), (-2, 1))]


def raw_sum(spec, row=0, modulus=1):
    out = (0, 0)
    for a, v, h, intercept, slope in spec:
        j0 = (row-a)*pow(v, -1, modulus) % modulus
        count = max(0, 1+(h-1-j0)//modulus)
        jtotal = j0*count+modulus*(count*(count-1)//2)
        out = vec_add(out, vec_add(scale(count, intercept), scale(jtotal, slope)))
    return out


def raw_value(spec, x):
    matches = [(intercept, slope, (x-a)//v) for a, v, h, intercept, slope in spec
               if x >= a and (x-a) % v == 0 and (x-a)//v < h]
    assert len(matches) == 1
    intercept, slope, j = matches[0]
    return vec_add(intercept, scale(j, slope))


def raw_square_sum(spec):
    out = 0
    for _, _, h, intercept, slope in spec:
        s0, s1, s2 = scalar_sums(h)
        out += s0*square(intercept) + 2*s1*sum(x*y for x,y in zip(intercept, slope)) + s2*square(slope)
    return out


def bound_with_radicals(a, b, c):
    """sqrt(a) <= sqrt(b)+sqrt(c)."""
    excess = a-b-c
    return excess <= 0 or excess*excess <= 4*b*c


def grade(p, q, broad):
    n = p*q
    pieces = profile(n)
    tot = raw_sum(pieces)
    # S and F below are n times the mathematical profiles.
    V = n*raw_square_sum(pieces)-square(tot)
    assert V > 0
    def S(x):
        return vec_add(scale(n, raw_value(pieces, x)), scale(-1, tot))
    def removed(x):
        return vec_add(vec_add(scale(p, raw_sum(pieces, x % p, p)),
                               scale(q, raw_sum(pieces, x % q, q))), scale(-2, tot))
    def projected(x):
        return vec_add(S(x), scale(-1, removed(x)))

    loss = F(0)
    for r in (p, q):
        sums = sum(square(vec_add(scale(r, raw_sum(pieces, j, r)), scale(-1, tot))) for j in range(r))
        loss += F(sums, r)
    E = V-loss
    assert 0 < E <= V and (V-E)*p*q <= V*16*(p+q)

    if not broad:
        direct = [raw_value(pieces, x) for x in range(n)]
        literal = [(sum(z[0] for z in direct[x % p::p]), sum(z[1] for z in direct[x % p::p]),
                    sum(z[0] for z in direct[x % q::q]), sum(z[1] for z in direct[x % q::q]))
                   for x in range(n)]
        for x, (rp, ip, rq, iq) in enumerate(literal):
            assert vec_add(vec_add(scale(n, direct[x]), scale(-p, (rp, ip))),
                           vec_add(scale(-q, (rq, iq)), tot)) == projected(x)
        assert sum(square(projected(x)) for x in range(n)) == n*E
        assert sum(square(S(x)) for x in range(n)) == n*V
        return {"sites": n}
    assert all(gcd(v, n) == 1 for _,v,_,_,_ in pieces)
    xs = sorted(set([0,1,p,q,n-1] + [(i*n//37+i*i) % n for i in range(37)]))
    # Direct physical counting in a full input row costs its cofactor in this control.
    for x in xs[:4]:
        for r in (p,q):
            direct = tuple(sum(raw_value(pieces, j)[k] for j in range(x % r, n, r))
                           for k in (0,1))
            assert raw_sum(pieces, x % r, r) == direct
    good = bad = effective = 0
    A = 4096
    for radius in (2, 4):
        assert min(p,q) > A*radius**2
        for x in xs:
            collision = False
            for a, v, h, _, _ in pieces:
                z = (x-a)*pow(v,-1,n) % n
                cap = min(n-1,isqrt((radius*A)**2*n//h))
                for r in (p,q):
                    j0 = z % r
                    count = max(0, 1+(h-1-j0)//r)-int(z<h)
                    assert count >= 0
                    if n//r <= cap and count:
                        collision = True
            if collision:
                bad += 1
            else:
                good += 1
                assert bound_with_radicals(square(removed(x)), F(4*len(pieces)**2*V,radius**2),
                                            F(4*square(S(x)),radius**4))
                # Check G_R <= P by an exact radical comparison.
                lhs = F((radius**2-2)**2*square(S(x)), radius**4)
                const = F(4*len(pieces)**2*V, radius**2)
                effective += lhs>const
                assert bound_with_radicals(lhs, const, F(square(projected(x))*V,E))
    assert effective and bad
    return {"cleared_site_stage_pairs": good,"local_collision_pairs": bad,
            "strictly_positive_public_lower_bounds":effective,
            "native_rows_cross_checked":8,"rough_modulus":n,
            "retained_fraction":str(E/V)}


small=[grade(p,q,False) for p,q in ((3,5),(5,7),(7,11),(11,13),(13,17),(19,23))]
# The zero flags are tested separately using native projection.
for fn in (lambda x: 9, lambda x:x%5):
    v=[fn(x) for x in range(35)]
    assert all(35*v[x]-5*sum(v[x%5::5])-7*sum(v[x%7::7])+sum(v)==0 for x in range(35))
print(json.dumps({"small_direct_sites":sum(a["sites"] for a in small),
                  "zero_controls":2,"large":grade(65537,65539,True)},sort_keys=True,indent=2))
