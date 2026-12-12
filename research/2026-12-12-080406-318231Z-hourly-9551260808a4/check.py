"""Exact small-input verification of the inverse-prime source and its signed means."""
from fractions import Fraction
from math import gcd, isqrt, prod
from collections import Counter
import json


def factor(n):
    out = {}
    d = 2
    while d*d <= n:
        while n % d == 0:
            n //= d
            out[d] = out.get(d, 0)+1
        d += 1
    if n > 1:
        out[n] = 1
    return out


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))


def symbol(n, x):
    """Independent binary Jacobi algorithm, including the x=1 convention."""
    n %= x
    result = 1
    while n:
        while n % 2 == 0:
            n //= 2
            if x % 8 in (3,5):
                result = -result
        if n % 4 == x % 4 == 3:
            result = -result
        n, x = x % n, n
    return result if x == 1 else 0


def accepted_pairs(n, length):
    modulus = 8*n
    for s in range(modulus+1, 2*modulus):
        if prime(s):
            r0 = pow(s, -1, modulus)
            for r in range(r0, length*modulus+1, modulus):
                if r % s:
                    yield s, r


def check_direct():
    n, length = 15, 17
    q = 8*n
    raw = Counter()
    for r in range(1, length*q+1):
        if gcd(r,q) != 1:
            continue
        s = q+pow(r, -1,q)
        if prime(s) and r % s:
            raw[s,r] += 1
    assert raw == Counter(accepted_pairs(n,length))
    return len(raw)


def check_means(n):
    X, J, p = isqrt(n), 32*n, min(factor(n))
    xs = list(range(1,X+1,2))
    local = {}
    table = {}
    for x in xs:
        outside = {v:e for v,e in factor(x).items() if n % v}
        local[x] = (0 if any(e%2 for e in outside.values()) else
                    prod((Fraction(v-1,v) for v in outside), start=Fraction(1)))
        table[x] = [symbol(h,x) for h in range(x)]
    totals = dict.fromkeys(xs,0)
    count = 0
    for s,r in accepted_pairs(n,J):
        H = s*r
        assert H % (8*n) == 1 and H % (s*s)
        for x in xs:
            totals[x] += table[x][H % x]
        count += 1
    complete = actual = baseline = worst_error = Fraction(0)
    bound = Fraction(X*(X+1), J) + 2*X*(Fraction(1,8*n)+Fraction(1,J))
    for y in range(1,X+1):
        if y % 2:
            actual += Fraction(totals[y],count)
            complete += local[y]
            a = isqrt(y)
            if a*a == y:
                baseline += prod((Fraction(v-1,v) for v in factor(a)),start=Fraction(1))
        error = abs(actual-complete)
        assert error <= bound
        if y < p:
            assert complete == baseline
        else:
            assert complete-baseline >= 1
        assert (actual-baseline > Fraction(1,2)) == (y >= p)
        worst_error = max(error,worst_error)
    return dict(N=n,progression_pairs=count,prefixes=X,
                max_error=str(worst_error),max_error_decimal=float(worst_error))


print(json.dumps(dict(raw_source_pairs=check_direct(),
                      cases=[check_means(n) for n in [15,25,35,77,105,143,221]]),
                 indent=2))
