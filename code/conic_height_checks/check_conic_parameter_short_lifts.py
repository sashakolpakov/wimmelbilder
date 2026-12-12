"""Exhaust the uniform projective-line law at small squarefree semiprimes."""
import json
from math import gcd
from check_six_prime_conic_smith_content import bezout, dot


def shortest(u, v):
    while True:
        if dot(v, v) < dot(u, u):
            u, v = v, u
        norm, uv = dot(u, u), dot(u, v)
        if 2*abs(uv) <= norm:
            return u
        k = (2*uv + norm) // (2*norm)
        v = (v[0]-k*u[0], v[1]-k*u[1])


def measure(p, q):
    N = p*q
    hit = 0
    for x, y in [(1, i) for i in range(p)]+[(0, 1)]:
        for s, t in [(1, i) for i in range(q)]+[(0, 1)]:
            a = x+p*((s-x)*pow(p, -1, q) % q)
            b = y+p*((t-y)*pow(p, -1, q) % q)
            g = gcd(a, b)
            assert gcd(N, g) == 1
            a, b = a//g, b//g
            g, A, B = bezout(a, b)
            assert g == 1
            m, n = shortest((a, b), (-N*B, N*A))
            assert (b*m-a*n) % N == 0
            square = m*m+n*n
            assert square and 3*square**2 <= 4*N**2
            content = gcd(m, n, N)
            if content > 1:
                assert content in (p, q)
                hit += 1
            else:
                k = gcd(m, n)
                assert gcd(N, k) == 1
                assert (b*(m//k)-a*(n//k)) % N == 0
    return {'primes':[p,q], 'projective_lines':(p+1)*(q+1), 'factor_hits':hit}


if __name__ == '__main__':
    print(json.dumps([measure(p, q) for p, q in [(3, 17),(7,11),(13,17),(29,31),(53,59),(61,67)]],
                     indent=2))
