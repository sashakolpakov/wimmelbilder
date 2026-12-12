"""Small exact enumerations for the cyclic quadric and its open chart."""
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, prod


def prime_powers(n):
    factors = {}
    p = 2
    while p <= n:
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
        p += 1
    return factors


def chi(a, p):
    return 1 if pow(a % p, (p - 1) // 2, p) == 1 else -1


def subsets(xs):
    for size in range(len(xs) + 1):
        yield from combinations(xs, size)


def check(dimension, modulus, report):
    n, ell = modulus, dimension
    half, inv_dim = pow(2, -1, n), pow(ell, -1, n)
    k = (ell - 1) // 2
    ell_star = (-1)**k * ell
    ps = prime_powers(n)
    units = [a for a in range(n) if gcd(a, n) == 1]
    by_twist = {b: 0 for b in units}
    closed = Counter()
    fixed = Counter()
    plus_hist = Counter()
    plus_closed_hist = Counter()
    sum_squares = Counter()
    fixed_coordinate_totals = {}
    open_points = {b: set() for b in units} if len(ps) == 1 else None

    def components(x):
        mean = sum(x) * inv_dim % n
        return half * (sum(v*v for v in x) - ell*mean*mean) % n, mean*mean % n

    twist_coefficient = {b: pow(b, -1, n) for b in units}
    for point in product(range(n), repeat=ell):
        var, square = components(point)
        t = (point[0] - point[1]) * half % n
        plus_hist[(var+square)%n] += 1
        sum_squares[(2*var+ell*square)%n] += 1
        if gcd(t+1,n) != 1:
            plus_closed_hist[(var+square)%n] += 1
        for b in units:
            if (var + twist_coefficient[b] * square) % n != 1:
                continue
            by_twist[b] += 1
            if len(set(point)) == 1:
                fixed[b] += 1
            if open_points is not None:
                if gcd(t+1, n) == 1:
                    open_points[b].add(point)
                else:
                    closed[b] += 1

    for b, count in by_twist.items():
        levels = [(1+b*t*t)%n for t in range(n)]
        fixed_coordinate_totals[b] = sum(plus_hist[v] for v in levels)
        augmented = fixed_coordinate_totals[b]
        torus_count = sum((x*x-b*t*t-1)%n == 0 for x,t in product(range(n),repeat=2))
        assert (augmented - torus_count) % ell == 0
        assert augmented == n**(2*k+1) * prod(1-Fraction(chi(ell_star*b,p),p**(k+1)) for p in ps)
        if len(ps) == 1:
            p = next(iter(ps))
            assert Fraction(sum(plus_closed_hist[v] for v in levels),augmented) == Fraction(
                p**(2*k), p**(2*k+1)-chi(ell_star*b,p)*p**k)
        report["fixed_coordinate_forms"] += 1
        expected = n**(2*k) * prod(1 + Fraction(chi(ell_star*b, p), p**k) for p in ps)
        assert count == expected
        assert fixed[b] == sum((t*t-b) % n == 0 for t in range(n))
        assert (count - fixed[b]) % ell == 0
        if open_points is not None:
            p = next(iter(ps))
            sign = chi(ell_star*b, p)
            assert Fraction(closed[b], count) == Fraction(p**k + (p-1)*sign, p*(p**k+sign))
            chart = set()
            for tail in product(range(n), repeat=ell-1):
                v = (tail[0],) + tail
                var, square = components(v)
                q = (var + twist_coefficient[b]*square) % n
                if gcd(q+1,n) != 1:
                    continue
                inv = pow(q+1,-1,n)
                point = [(2*u*inv) % n for u in v]
                t = (1-q)*inv
                point[0] = (point[0]+t) % n
                point[1] = (point[1]-t) % n
                chart.add(tuple(point))
            assert chart == open_points[b]
            report["chart_images"] += 1
        report["cyclic_forms"] += 1
    diagonal = sum(sum_squares[ell*(t*t+1)%n] for t in range(n))
    assert diagonal % ell == len(units)%ell
    report["diagonal_totient_comparisons"] += 1

    for tags in product(units[:4], repeat=2):
        for offset in units[:4]:
            words = [(offset * prod(g**e for g, e in zip(tags, bits))) % n
                     for bits in product((0,1), repeat=len(tags))]
            avg = Fraction(sum(by_twist[w] for w in words), len(words)*n**(2*k))
            support = [s for s in subsets(tuple(ps))
                       if all(prod(chi(g,p) for p in s) == 1 for g in tags)]
            direct = sum(Fraction(prod(chi(ell_star*offset,p) for p in s),prod(s)**k) for s in support)
            assert avg == direct
            roots = sum(sum((v*v-w)%n == 0 for v in range(n)) for w in words)
            assert (sum(by_twist[w] for w in words)-roots) % ell == 0
            signed_integer = sum((-1)**len(s) * (n//prod(s)) * prod(chi(offset,p) for p in s) for s in support)
            assert (sum(fixed_coordinate_totals[w] for w in words) - len(words)*signed_integer) % ell == 0
            report["mask_panels"] += 1


def check_ternary(n, report):
    ps = prime_powers(n)
    binary = Counter((x*x+y*y)%n for x,y in product(range(n), repeat=2))
    for b in range(1,n):
        if gcd(b,n) != 1:
            continue
        roots = sum((x*x-b)%n == 0 for x in range(n))
        for a, modulus in ((-b,2**(len(ps)+1)),(-3*b,3)):
            if gcd(a,n) != 1:
                continue
            count = sum(binary[(1+a*z*z)%n] for z in range(n))
            assert count % modulus == roots % modulus
            report["ternary_residues"] += 1


if __name__ == "__main__":
    totals = Counter()
    for pair in ((3,5),(3,7),(3,25),(3,35),(5,3),(5,7),(5,9),(7,3)):
        check(*pair,totals)
    for n in (15,35,45,55,77):
        check_ternary(n,totals)
    print(json.dumps(dict(totals),sort_keys=True,indent=2))
