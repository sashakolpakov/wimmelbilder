"""Exact boundary isolation and divisor recovery for supplied Laurent mode bands.

Run with python-flint and sympy. The small fixed-dimensional window routine
uses the determinant budget of trace-factor-progressions.py. The asymptotic
theorem uses dimension proportional to the bit length.
"""
from fractions import Fraction
from functools import lru_cache
import json
from math import gcd
from flint import fmpz_mat, fmpz_poly
from sympy import Poly, Rational, Symbol, divisors

X = Symbol("x")


def equality_polynomials(n, terms, denominator, center, width):
    low_degree = min(0, min(terms))
    numerator = sum(coefficient * n ** max(-k, 0) * X ** (k-low_degree)
                    for k, coefficient in terms.items())
    scale = denominator * X ** (-low_degree)
    return [Poly(numerator - bound * scale, X, domain="QQ")
            for bound in (center-width, center+width)]


def intervals_of_integers(polys, first, last):
    critical = {first, last}
    for poly in polys:
        for (left, right), _ in poly.intervals(eps=Rational(1, 4)):
            for point in range(int(left.p // left.q)-1, int(right.p // right.q)+3):
                if first <= point <= last:
                    critical.add(point)
    patches = []
    def include(start, end):
        if start > end:
            return
        if polys[0].eval(start) >= 0 and polys[1].eval(start) <= 0:
            if patches and patches[-1][1] + 1 == start:
                patches[-1][1] = end
            else:
                patches.append([start, end])
    previous = first-1
    for point in sorted(critical):
        include(previous+1, point-1)
        include(point, point)
        previous = point
    return patches


@lru_cache(maxsize=None)
def window(n, lower, dim):
    m = 0
    while n**(m+1) <= lower**dim:
        m += 1
    det0 = n**(m*(m+1)//2)
    bound = lower**(4*m*dim)
    constant = dim**(2*dim) * 2**(dim*(dim-1)) * det0**4
    lo, hi = 0, lower+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if constant * mid**(2*dim*(dim-1)) < bound:
            lo = mid
        else:
            hi = mid
    return m, lo


def divisor_candidates(n, lower, center, radius, dim, m, stride):
    # Scaled coefficient lattice of powers of the monic x+center.
    f = fmpz_poly([center*pow(stride,-1,n) % n, 1])
    rows = [f**i * n**max(m-i, 0) for i in range(dim)]
    mat = fmpz_mat([[row[j] * radius**j for j in range(dim)] for row in rows])
    red, trans = mat.lll(transform=True, gram="exact")
    assert trans*mat == red
    vec = list(map(int, red.tolist()[0]))
    assert dim * sum(v*v for v in vec) < lower**(2*m)
    assert any(vec) and all(c % radius**j == 0 for j,c in enumerate(vec))
    g = fmpz_poly([c // radius**j for j,c in enumerate(vec)])
    return [center+stride*int(root) for root, _ in g.roots() if abs(root) <= radius]


def run(name, n, terms, denominator, center, width, first, last, stride=1, residue=0):
    assert gcd(stride, n) == 1
    polys = equality_polynomials(n, terms, denominator, center, width)
    patches = intervals_of_integers(polys, first, last)
    recovered = set()
    lll = singletons = 0
    for left, right in patches:
        start = left
        while start <= right:
            base = 1 << (start.bit_length()-1)
            finish = min(right, 2*base-1)
            m, radius = window(n, base, 12)
            address = start + (residue-start) % stride
            for a in range(address, finish+1, (2*radius+1)*stride):
                if radius:
                    lll += 1
                    candidates = divisor_candidates(n, base, a+radius*stride, radius, 12, m, stride)
                else:
                    singletons += 1
                    candidates = [a]
                recovered.update(d for d in candidates if a <= d <= min(finish, a+2*radius*stride)
                                 and 1 < d < n and n % d == 0)
            start = finish+1
    def qualifies(x):
        val = sum(coef * (Fraction(x)**k if k >= 0 else Fraction(n, x)**(-k))
                  for k,coef in terms.items())
        return abs(val / denominator - center) <= width
    truth = [int(d) for d in divisors(n) if first <= d <= last and 1 < d < n and (d-residue) % stride == 0 and qualifies(d)]
    assert truth == sorted(recovered)
    if last-first <= 5000:
        actual = {x for a,b in patches for x in range(a, b+1)}
        assert actual == {x for x in range(first,last+1) if qualifies(x)}
    return dict(name=name, n=n, terms=terms, denominator=denominator, center=str(center),
                width=str(width), stride=stride, residue=residue, tested_range=[first,last], patches=patches,
                counts=[lll,singletons], divisors=truth)


def raised_sum(n, anchor, power):
    # Reduce (x+n/x-anchor)^power to the integral x,y normal form at xy=n.
    laurent = Poly((X*X - anchor*X + n)**power, X)
    terms = {}
    for (degree,), coefficient in laurent.terms():
        k = degree-power
        scale = n**max(-k, 0)
        assert int(coefficient) % scale == 0
        terms[k] = int(coefficient) // scale
    return terms


def check_denominators():
    # Enumerate unit residues even for non-squarefree denominators.
    cases = []
    for n, modulus, terms in [(1009*1013, 24, {2:1,0:-1}),
                              (1009*1013, 24, {-2:1,0:-1}),
                              (1009*1013, 240, {4:1,0:-1}),
                              (1009*1013, 24, {1:1,-1:-1}),
                              (101*103, 35, {2:1,0:-1})]:
        assert gcd(n,modulus)==1
        vals = []
        for r in range(modulus):
            if gcd(r,modulus) == 1:
                s = n*pow(r,-1,modulus) % modulus
                vals.append(sum(c*pow(r if j>=0 else s, abs(j), modulus)
                                for j,c in terms.items()) % modulus)
        cases.append(dict(n=n,modulus=modulus,terms=terms,universal=not any(vals)))
    assert [x["universal"] for x in cases] == [True,True,True,False,False]
    return cases


def main():
    n = 1009*1013
    cases = [
        run("balanced unit width",n,{1:1,-1:1},1,2022,1,512,2047),
        run("zero-width rational reciprocal",n,{-1:1},2,Fraction(1013,2),0,512,2047),
        run("two real roots in separate pieces",1009*1031,{1:1,-1:1},1,2040,0,512,2047),
        run("empty",n,{1:1,-1:1},1,2000,1,512,2047),
        run("unbalanced mixed mode",101*10007,{2:1,-1:-1},1,194,1,64,127),
        run("repeated prime and equality",101**2*103,{1:1},1,101,0,64,127),
        run("pure cofactor",1009*1013,{-1:1},1,1009,0,512,2047),
        run("higher tensor degree broad band", n,raised_sum(n,2000,8),1,0,22**8,512,2047),
        run("larger operands",1000003*1000033,{1:1,-1:1},1,2000036,1,2,1100000),
        run("unit-valued divided mode",n,{2:1,0:-1},24,(1009**2-1)//24,1,512,2047),
        run("restricted universal divisor 19^4",n,{4:1,3:-8,2:24,1:-32,0:16},
            19**4, 53**4,1,512,2047,19,2),
        run("same band empty on another address",n,{1:1,-1:1},1,2022,1,512,2047,19,3),
        run("very large written stride",n,{1:1},1,1020,100,512,2047,2**63,1013),
        run("small factor singleton branch",3*10007,{1:1},1,3,0,2,7),
    ]
    assert cases[10]["divisors"] == [1009] and not cases[11]["divisors"]
    assert cases[12]["divisors"] == [1013] and cases[13]["divisors"] == [3]
    assert cases[1]["divisors"] == [1009] and cases[2]["divisors"] == [1009,1031]
    assert not cases[3]["divisors"] and cases[4]["divisors"] == [101]
    assert cases[8]["divisors"] == [1000003,1000033]
    print(json.dumps(dict(cases=cases, universal_divisibility=check_denominators(),
                          lll=sum(x["counts"][0] for x in cases),
                          singleton=sum(x["counts"][1] for x in cases)),
                     indent=2,sort_keys=True))

if __name__ == "__main__":
    main()
