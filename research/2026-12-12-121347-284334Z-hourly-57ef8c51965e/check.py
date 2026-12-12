"""Exact fixture checks for the central shift, increments and signed AP condition."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt
import json
from flint import fmpz_mat, fmpz_poly


def roots(n):
    return [x for x in range(n) if x * (x - 1) % n == 0]


def pair_count(n, r):
    zeros = gcd(r, n)
    if zeros * gcd(r - 1, n) * gcd(r + 1, n) != n:
        return 0
    if zeros == n:
        return 4
    return 1 if zeros == 1 else 2


def moment(n, h, offsets):
    return 4*h + 2*sum((h-r)*(-1)**r*pair_count(n,r) for r in offsets)


def small():
    totals = Counter()
    for n in range(3, 82, 2):
        fixed = roots(n)
        midpoint = n//2
        coefficients = Counter()
        for x in range(n):
            coefficients[x*(x-1) % n] += (-1)**((x+midpoint) % n)
        assert {k:v for k,v in coefficients.items() if v} == {(-pow(4, -1, n)) % n:1}
        totals['midpoints'] += 1
        tr = [sum((-1)**((x+b) % n) for x in fixed) for b in range(n)]
        for b in range(n):
            assert tr[b] + tr[(b+1) % n] == 2 * int((-b-1) % n in fixed)
            totals['adjacent_checks'] += 1
        if len(fixed) != 4 or any(n % (a*a) == 0 for a in range(2,isqrt(n)+1)):
            continue
        for r in range(n):
            support = any((r-i)*(r-j) % n == 0 for i,j in combinations((-1,0,1),2))
            actual = sum((x+r) % n in fixed for x in fixed)
            assert bool(actual) == support and actual == pair_count(n,r)
            totals['offsets'] += 1
        for h in range(1,n+1):
            direct = sum(((-1)**h*tr[(b+h) % n]-tr[b])**2 for b in range(n))
            assert direct == 4*moment(n,h,range(1,h))
            totals['lengths'] += 1
    return dict(totals)


def list_block(n, center, i, j, radius):
    linear = (2*center-i-j) % n
    constant = ((center-i)*(center-j)) % n
    poly = fmpz_poly([constant,linear,1])
    m = (2*n-1).bit_length()
    monomial = fmpz_poly([0,1])
    rows = [n**(m-a)*monomial**b*poly**a for a in range(m) for b in (0,1)]
    rows.append(poly**m)
    dim = 2*m+1
    scales = [radius**k for k in range(dim)]
    lattice = fmpz_mat([[row[k]*scales[k] for k in range(dim)] for row in rows])
    short = lattice.lll().tolist()[0]
    assert all(x % sc == 0 for x,sc in zip(short,scales))
    unscaled = fmpz_poly([x//sc for x,sc in zip(short,scales)])
    return [center+int(z) for z,_ in unscaled.roots() if abs(z)<=radius and poly(z) % n == 0]


def windows(n,h):
    radius = isqrt(n)//16
    offsets = set()
    blocks = 0
    for start in range(1,h,2*radius+1):
        for i,j in combinations((-1,0,1),2):
            values = list_block(n,start+radius,i,j,radius)
            offsets.update(r for r in values if 1<=r<h)
            blocks += 1
    exact = roots(n)
    direct_offsets = sorted({(y-x) % n for x in exact for y in exact if 1 <= (y-x) % n < h})
    assert sorted(offsets) == direct_offsets
    # Directly form the physical traces at every starting point.
    tr = [sum((-1)**((x+b)%n) for x in exact) for b in range(n)]
    direct = sum(((-1)**h*tr[(b+h)%n]-tr[b])**2 for b in range(n))
    assert 4*moment(n,h,offsets) == direct
    return dict(n=n,h=h,quadratic_block_calls=blocks,offsets=sorted(offsets),
                n_times_mean_square=direct)


def least_distance(k,n):
    return min(k%n,(-k)%n)


def obstruction():
    p,q = 1000000007,1000000009
    n = p*q
    a,d = 12345678901234567,45678901234567891
    weights = [Fraction(9,16),Fraction(9,16),Fraction(-1,8)]
    H,V = len(weights),sum(map(abs,weights))
    assert sum(weights) == 1
    assert 1/(4096*H*V**2) > Fraction(1,isqrt(p))+Fraction(4,n)
    for x in range(1000001):
        v = x*(x-1)%n
        if v and 64*V*least_distance(a*v,n)<n and 64*V*H*least_distance(d*v,n)<n:
            phases = [least_distance((a+j*d)*v,n) for j in range(H)]
            assert max(phases)*32*V < n
            return dict(n=n,first_nonroot=x,v=v,angle_distance_numerators=phases,angle_denominator=n)
    return dict(n=n,first_nonroot=None)


if __name__ == '__main__':
    print(json.dumps(dict(small=small(),windows=windows(10403,120),AP=obstruction()),indent=2,sort_keys=True))
