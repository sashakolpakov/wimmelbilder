"""Exact small-fixture checks. Run with Python 3.9 or later."""
import itertools
import json
from collections import Counter
from functools import lru_cache
from math import gcd, prod


def prime_powers(n):
    result = []
    p = 2
    while p * p <= n:
        q = 1
        while n % p == 0:
            n //= p
            q *= p
        if q > 1:
            result.append((p, q))
        p += 1
    if n > 1:
        result.append((n, n))
    return result


def jacobi(z, n):
    sign = 1
    for p, q in prime_powers(n):
        residue = pow(z, (p - 1) // 2, p)
        if residue == 0:
            return 0
        while q > 1:
            sign *= 1 if residue == 1 else -1
            q //= p
    return sign


def divide_monic(a, b):
    a = a.copy()
    quotient = [0] * (len(a) - len(b) + 1)
    nonzero = [(j, v) for j, v in enumerate(b) if v]
    for offset in reversed(range(len(quotient))):
        coeff = a[offset + len(b) - 1]
        quotient[offset] = coeff
        if coeff:
            for j, value in nonzero:
                a[offset + j] -= value * coeff
    return quotient, a[:len(b) - 1]


@lru_cache(None)
def cyclotomic(n):
    result = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            result, remainder = divide_monic(result, cyclotomic(d))
            assert not any(remainder)
    return result


def same_at_root(n, left, right):
    difference = [left.get(k, 0) - right.get(k, 0) for k in range(n)]
    _, remainder = divide_monic(difference, cyclotomic(n))
    assert not any(remainder), (n, remainder)


def in_disk_sum(n, a, allowed):
    result = Counter()
    for z in range(n):
        if gcd(z, n) == 1 and allowed(z):
            r = a * (2 - z - pow(z, -1, n)) % n
            result[r] += jacobi(z, n)
    return result


def gaussian_disk(n, a, sign):
    result = Counter()
    weight = jacobi(sign, n)
    for x in range(n):
        phase = -x*x if sign == 1 else 4 + x*x
        result[a * phase % n] += weight
    return result


def by_local_gaussians(n, a, exclusions):
    terms = [(0, 1)]
    for p, q in prime_powers(n):
        other = n // q
        exponent_unit = pow(other, -1, q) * a % q
        local = Counter()
        for sign in (-1, 1):
            if all((sign - k) % p for k in exclusions):
                local.update(gaussian_disk(q, exponent_unit, sign))
        terms = [(r + other * j, b * c)
                 for r, b in terms for j, c in local.items()]
    result = Counter()
    for r, b in terms:
        result[r % n] += b
    return result


def run():
    cases = [9, 25, 27, 49, 81, 225, 675, 1225]
    exclusions = [(), (0,), (1,), (-1,), (-1, 1), (2,), (4,), (6,),
                  (1, 4), (4, 6)]
    count = Counter()
    for n in cases:
        components = prime_powers(n)
        valid = sum(gcd(z*(z-1), n) == 1 for z in range(n))
        assert valid == prod(q // p * (p - 2) for p, q in components)
        count["admissible_count_checks"] += 1
        for a in [-5, -2, 1, 2, 5]:
            if gcd(a, n) != 1:
                continue
            for excluded in exclusions:
                raw = in_disk_sum(n, a, lambda z: all(gcd(z-k, n) == 1 for k in excluded))
                same_at_root(n, raw, by_local_gaussians(n, a, excluded))
                saturated = [gcd(n, pow(prod(s-k for k in excluded), n.bit_length(), n))
                             for s in (-1, 1)]
                if any(1 < d < n for d in saturated):
                    assert all(n % d == 0 and gcd(d, n // d) == 1 for d in saturated)
                    count["proper_support"] += 1
                elif saturated == [n, n]:
                    same_at_root(n, raw, {})
                    count["neither_disk"] += 1
                elif saturated == [1, 1]:
                    count["both_disks"] += 1
                else:
                    s = -1 if saturated[0] == 1 else 1
                    same_at_root(n, raw, gaussian_disk(n, a, s))
                    count["one_disk"] += 1
        for h in (1, 2, 5):
            if gcd(h, n) > 1:
                continue
            for t in range(n):
                z = (1 + h*t) % n
                if gcd(t*z, n) > 1:
                    continue
                u = t * pow(z, -1, n) % n
                assert jacobi(t*u, n) == jacobi(z, n)
                assert (u-t)*pow(4, -1, n) % n == (2-z-pow(z,-1,n))*pow(4*h,-1,n) % n
                count["unit_substitutions"] += 1
    for p, q in sorted(set(itertools.chain.from_iterable(map(prime_powers, cases)))):
        for a in (-5, -2, 1, 2, 5):
            if a % p == 0:
                continue
            for r in range(p):
                raw = in_disk_sum(q, a, lambda z: z % p == r)
                sign = -1 if r == p-1 else 1 if r == 1 else 0
                expected = gaussian_disk(q, a, sign) if sign else {}
                same_at_root(q, raw, expected)
                count["prime_power_disks"] += 1
    for m in (3, 5, 7, 9, 15, 21):
        nn, n = m*m, m**3
        image = set()
        for t in range(nn):
            if gcd(t, m) > 1:
                continue
            s = t * pow(1 + m*t*pow(2,-1,nn), -1, nn) % nn
            assert t == s * pow(1 - m*s*pow(2,-1,nn), -1, nn) % nn
            image.add(s)
        assert len(image) == sum(gcd(t,m) == 1 for t in range(nn))
        count["cube_bijection_points"] += len(image)
        for a in (1, 2):
            raw = Counter()
            for t in range(n):
                if gcd(t,m) > 1:
                    continue
                z = 1 + m*t
                u = t * pow(z, -1, n) % n
                phase = (u-t)*a*a*pow(4,-1,n) % n
                s = t * pow(1+m*t*pow(2,-1,nn), -1, nn) % nn
                assert phase % m == 0 and phase//m == -s*s*a*a*pow(4,-1,nn) % nn
                assert jacobi(t*u,n) == 1
                raw[phase//m] += 1
                count["cube_phases"] += 1
            same_at_root(nn, raw, {})
            count["vanishing_cube_sums"] += 1
    print(json.dumps(dict(count), sort_keys=True, indent=2))


if __name__ == "__main__":
    run()
