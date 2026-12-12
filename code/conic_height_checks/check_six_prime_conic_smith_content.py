"""Check the integral seed parametrization on the peer's 72 conics (standard library)."""
from pathlib import Path
from math import gcd, prod
from itertools import combinations, product
from collections import Counter
import hashlib
import json
import sys


def bezout(a, b):
    r, s, t, R, S, T = a, 1, 0, b, 0, 1
    while R:
        q = r // R
        r, s, t, R, S, T = R, S, T, r-q*R, s-q*S, t-q*T
    return (r, s, t) if r >= 0 else (-r, -s, -t)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def primitive(v):
    k = gcd(*v)
    assert k
    sign = 1 if next(x for x in v if x) > 0 else -1
    return tuple(sign*x//k for x in v)


def basis(w):
    x, y, z = w
    g, s, t = bezout(x, y)
    if g == 0:
        return (1, 0, 0), (0, z, 0), w
    unit, m, n = bezout(g, z)
    assert unit == 1
    return (-t, s, 0), (-n*(x//g), -n*(y//g), m), w


def matrix(coeffs, w):
    u, v, w = basis(w)
    assert dot(cross(u, v), w) == 1

    def bilinear(i, j):
        return sum(c*x*y for c, x, y in zip(coeffs, i, j))

    assert bilinear(w, w) == 0
    a, b, c = bilinear(u, u), 2*bilinear(u, v), bilinear(v, v)
    d, e = 2*bilinear(w, u), 2*bilinear(w, v)
    G = ((d, e, 0), (0, d, e), (-a, -b, -c))
    M = [tuple(dot(row, col) for col in zip(*G)) for row in zip(u, v, w)]
    return M, (a, c, d, e), (u, v, w)


def smith(M):
    one = gcd(*(x for row in M for x in row))
    two = gcd(*(x for u, v in combinations(M, 2) for x in cross(u, v)))
    det = abs(dot(M[0], cross(M[1], M[2])))
    return one, two//one, det//two


def image(M, u, v):
    return tuple(dot(row, (u*u, u*v, v*v)) for row in M)


def linear_content(odd_D, a, c, d, e):
    # Parity linear form is (a,c), odd-prime form is (d,e).
    return d + odd_D*((a-d) % 2), e + odd_D*((c-e) % 2)


def main(filename):
    raw = Path(filename).read_bytes()
    records = json.loads(raw)
    marks = Counter()
    strata = Counter()
    for N, labels, A, B, eps, seed, minimum_points in records:
        helpers = [p for p in labels if A*B % p == 0]
        assert prod(helpers) == A*B and len(set(helpers)) == len(helpers)
        assert gcd(2*A*B, N) == 1
        w = primitive(seed)
        diag = (A, -B, -eps)
        M, (a, c, d, e), (i, j, w) = matrix(diag, w)
        D = 2*A*B
        assert smith(M) == (1, 2, D)
        strata[str(2**(1+len(helpers)))] += 1
        s, t = linear_content(A*B, a, c, d, e)
        assert gcd(s, t, D) == 1

        def check(u, v):
            u, v = primitive((u, v))
            xy = image(M, u, v)
            assert gcd(*xy) == gcd(D, s*u+t*v)
            assert dot(diag, [x*x for x in xy]) == 0
            marks['primitive_parameter_checks'] += 1
            return primitive(xy)

        for u, v in product(range(-8, 9), repeat=2):
            if gcd(u, v) == 1:
                check(u, v)
        for bits in product((0, 1), repeat=len(helpers)+1):
            # Manufacture one parameter with this exact content. Construct it modulo
            # D by CRT, then remove ambient gcd (coprime to D by construction).
            cur, m, n = 1, 0, 0
            primes = [2, *helpers]
            for p, bad in zip(primes, bits):
                if bad:
                    r, t0 = -t % p, s % p
                elif s % p:
                    r, t0 = 1, 0
                else:
                    r, t0 = 0, 1
                m += cur*(((r-m)*pow(cur, -1, p)) % p)
                n += cur*(((t0-n)*pow(cur, -1, p)) % p)
                cur *= p
            m, n = primitive((m, n))
            assert gcd(*image(M, m, n)) == prod(p for p,z in zip(primes,bits) if z)
            check(m, n)
            marks['exact_prescribed_content_divisors'] += 1
        assert check(-e, d) == w
        marks['tangent_returns'] += 1
        for trip in minimum_points:
            # Independent minimum data are only used as known rational points.
            adj_u, adj_v = cross(j, w), cross(w, i)
            m, n = dot(adj_u, trip), dot(adj_v, trip)
            assert check(*((-e, d) if (m, n) == (0, 0) else (m, n))) == primitive(trip)
            marks['recorded_minimizers_round_tripped'] += 1
        marks['conics'] += 1

    return {'fixture_sha256': hashlib.sha256(raw).hexdigest(),
            'checks': dict(marks), 'conics_by_number_of_content_divisors': dict(strata),
            'native_factorizations_used': False,
            'scope': 'Exact integral parametrization, each possible content divisor and the recorded rational points; input fixture supplies rational seeds and minima.'}


if __name__ == '__main__':
    fixture = sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('six-prime-conic-veronese-fixtures.json')
    print(json.dumps(main(fixture), indent=2, sort_keys=True))
