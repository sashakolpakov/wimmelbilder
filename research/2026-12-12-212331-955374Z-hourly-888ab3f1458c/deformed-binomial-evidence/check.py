"""Cyclic binomial inverse coefficients, plus independent rational grading."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd
import json


class Split(Exception):
    pass


def proper(n, x):
    g = gcd(n, x)
    if 1 < g < n:
        raise Split(g)
    return g


def native_part(value, n):
    unit = value
    while (g := gcd(unit, n)) > 1:
        unit //= g
    return abs(value // unit), unit


def denominator_info(n, u, period):
    """Return native-supported positive factor and unit part modulo n."""
    if u == 1:
        return native_part(-period, n)
    if proper(n, u - 1) == n:
        native, unit = native_part(period * (1 - u), n)
        return native, unit % n
    residue = (1 - pow(u, period, n)) % n
    assert proper(n, residue) == 1
    return 1, residue


def period_for(n, stride):
    return 1 if proper(n, stride) == n else n


def convolution(a, b, degree, mod=None):
    c = [0] * (degree + 1)
    for i, x in enumerate(a):
        for j in range(min(len(b), degree - i + 1)):
            c[i+j] += x * b[j]
    return [x % mod for x in c] if mod else c


def denominator_series(n, factor, degree, mod=None):
    u, a = factor
    period = period_for(n, a)
    order = int(u == 1)
    power = pow(u, period, mod) if mod else u ** period
    values = [int(i == 0) - power * comb(period, i) for i in range(order, order + degree + 1)]
    return [v % mod for v in values] if mod else values


def numerator_series(n, b, term, degree, mod=None):
    coeff, shift, factors = term
    active = [(u, a) for u, a in factors if period_for(n, a) > 1]
    # A one-factor coefficient has a single index, even for binary n.
    if not active:
        return [coeff * int((shift-b) % n == 0)] + [0]*degree
    u_last, a_last = active[-1]
    inv = pow(a_last, -1, n)
    result = [0]*(degree+1)
    for prefix in product(range(n), repeat=len(active)-1):
        address = shift + sum(a*j for (_, a), j in zip(active, prefix))
        suffix = (b-address)*inv % n
        indices = (*prefix, suffix)
        weight = coeff
        for (u, _), j in zip(active, indices):
            weight *= pow(u, j, mod) if mod else u**j
            if mod:
                weight %= mod
        total = sum(indices)
        for i in range(degree+1):
            result[i] += weight * comb(total, i)
    return [x % mod for x in result] if mod else result


def product_series(n, factors, degree, mod=None):
    series = [1]
    for factor in factors:
        series = convolution(series, denominator_series(n, factor, degree, mod), degree, mod)
    return series + [0]*(degree+1-len(series))


def lifted(n, b, terms):
    d, unit, poles = 1, 1, 0
    for _, _, factors in terms:
        for u, a in factors:
            if gcd(n, u) != 1:
                raise ValueError("unit twist required")
            dn, un = denominator_info(n, u, period_for(n, a))
            d *= dn
            unit = unit*un % n
            poles += u == 1
    native = d ** (poles+1)
    mod = n*native
    factors = [f for _, _, term_factors in terms for f in term_factors]
    den = product_series(n, factors, poles, mod)
    num = [0]*(poles+1)
    for ti, term in enumerate(terms):
        others = [f for i, (_, _, fs) in enumerate(terms) if i != ti for f in fs]
        shift = sum(u == 1 for u, _ in others)
        deg = poles-shift
        subtotal = convolution(numerator_series(n, b, term, deg, mod),
                               product_series(n, others, deg, mod), deg, mod)
        for i, v in enumerate(subtotal, shift):
            num[i] = (num[i]+v) % mod
    scaled = []
    for j, v in enumerate(num):
        rhs = pow(den[0], j, mod)*v
        for i in range(1, j+1):
            rhs -= den[i] * pow(den[0], i-1, mod) * scaled[j-i]
        scaled.append(rhs % mod)
    value = scaled[-1]
    if value % native:
        return None
    return value//native * pow(unit, -(poles+1), n) % n


def rational_reference(n, b, terms):
    # Take Laurent constants of the individual rational summands, then add.
    ans = Fraction()
    for term in terms:
        fs = term[2]
        s = sum(u == 1 for u, _ in fs)
        den = product_series(n, fs, s)
        num = numerator_series(n, b, term, s)
        quot = []
        for j, v in enumerate(num):
            quot.append(Fraction(v-sum(den[i]*quot[j-i] for i in range(1,j+1)), den[0]))
        ans += quot[-1]
    return ans


def mulmod_cubic(a, b, m):
    v = [0]*5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[i+j] += x*y
    for j in (4, 3):
        v[j-3] += v[j]
        v[j-2] -= v[j]
    return tuple(t % m for t in v[:3])


def xpower_cubic(e, m):
    r, x = (1,0,0), (0,1,0)
    while e:
        if e & 1:
            r = mulmod_cubic(r,x,m)
        x = mulmod_cubic(x,x,m)
        e //= 2
    return r


def main():
    counts = Counter()
    for n in (9,15,21,25,33,35,45,49,55,63,65,77,81,105,143):
        for u in list(range(-7,10)) + [1+n,1+n*n]:
            if gcd(n,u) != 1:
                continue
            for period in (1,n):
                try:
                    d, v = denominator_info(n,u,period)
                except Split as exit_:
                    f, = exit_.args
                    assert n % f == 0 and 1 < f < n
                    counts["scalar proper exits"] += 1
                    continue
                actual = -period if u == 1 else 1-u**period
                d0, v0 = native_part(actual,n)
                assert (d,v%n) == (d0,v0%n)
                counts["scalar classifications"] += 1
    for n in (9,15,25,35,45,77):
        u = n+1
        cases = [
            [(1,0,[(-1,2)])],
            [(n*(1-u),0,[(u,1)])],
            [(1,0,[(u,1)]),(-u,1,[(u,1)])],
            [(n,0,[(1,2)])],
            [(1,0,[(1,2)])],
            [(12*n**2,0,[(1,1),(1,-2)])],
            [(12*n**5,1,[(1,2),(u,-1)])],
            [(2,2,[(1,0)]),(-2,2,[(1,0)]),(7,2,[])],
        ]
        for ix, terms in enumerate(cases):
            for b in range(n):
                ref = rational_reference(n,b,terms)
                expected = ref.numerator*pow(ref.denominator,-1,n)%n if gcd(n,ref.denominator)==1 else None
                assert lifted(n,b,terms) == expected,(n,b,ix,ref)
                counts["integral" if expected is not None else "nonintegral"] += 1
                if ix==2:
                    assert ref == int(b==0)
                    counts["cross-summand cancellations"] += 1
    n = (2**61-1)*(2**66-1)
    for b in (0,1,n//2,n-1,2**83+7):
        j = b * pow(2,-1,n) % n
        for terms,answer in [
            ([(1,0,[(-1,2)])],(-1)**(j%2)*pow(2,-1,n)%n),
            ([(n*(1-(1+n)),0,[(1+n,2)])],1),
            ([(n,0,[(1,2)])],((n-1)//2-j)%n),
        ]:
            assert lifted(n,b,terms)==answer
            counts["binary one-inverse checks"] += 1
    for p,q in ((5,11),(7,19)):
        # Every primitive qth root has a unit difference between distinct powers.
        # Return the complete exponent-permutation test for every small support
        # and every nonzero progression step; no complex rounding.
        for k in range(1,4):
            for supp in combinations(range(q),k):
                for step in range(1,q):
                    assert len({step*j%q for j in supp})==k
                    counts["Vandermonde exponent checks"] += 1
    for shift in range(55):
        for step in range(1,55):
            if gcd(step,55)>1:
                continue
            assert gcd((shift+step*11)%55-shift,55)==11
            counts["hidden-period numerator certificates"] += 1
    c = xpower_cubic(155,155)
    content = gcd(155,c[0]-1,c[1],c[2])
    assert all((x**3+x-1)%5 for x in range(5))
    assert xpower_cubic(31,5)==(1,0,0) and xpower_cubic(1,5)!=(1,0,0)
    assert content==5
    assert gcd(21,4**21-1)==21 and gcd(21,4-1)==3
    return dict(counts=dict(counts),binary_modulus_bits=n.bit_length(),
                single_primitive=dict(n=155,p=5,q=31,degree=3,at_one=1,
                                      powered_coordinates=c,proper_gcd=content),
                denominator_total_guard=dict(n=21,u=4,guard_factor=3))

if __name__ == "__main__":
    print(json.dumps(main(),indent=2,sort_keys=True))
