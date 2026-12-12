"""Exact certificate-lattice replay on the first original all-unit N=4087 rectangle."""
import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path


def dot(x, y, weights):
    return sum(w*a*b for w, a, b in zip(weights, x, y))


def gs(basis, weights):
    stars, mu, lens = [], [], []
    for x in basis:
        coeffs = [dot(x, star, weights) / sq for star, sq in zip(stars, lens)]
        star = [Fraction(c) for c in x]
        for row, coeff in zip(stars, coeffs):
            star = [v-coeff*u for u, v in zip(row, star)]
        stars.append(star)
        mu.append(coeffs)
        lens.append(dot(star, star, weights))
    return mu, lens


def reduce_basis(basis, weights):
    basis = [list(x) for x in basis]
    i = 1
    while i < len(basis):
        for j in range(i-1, -1, -1):
            mu, sq = gs(basis, weights)
            n = round(mu[i][j])
            basis[i] = [a-n*b for a, b in zip(basis[i], basis[j])]
        mu, sq = gs(basis, weights)
        if sq[i] >= (Fraction(3,4)-mu[i][i-1]**2)*sq[i-1]:
            i += 1
        else:
            basis[i-1], basis[i] = basis[i], basis[i-1]
            i = max(1, i-1)
    return basis


def short_vectors(basis, weights, cap):
    basis = reduce_basis(basis, weights)
    mu, sq = gs(basis, weights)
    coef = [0,0,0]
    def visit(i, rem):
        if i < 0:
            v = tuple(sum(coef[j]*basis[j][a] for j in range(3)) for a in range(3))
            if any(v) and next(t for t in v if t) > 0:
                yield v
            return
        shift = sum((mu[j][i]*coef[j] for j in range(i+1, 3)), Fraction(0))
        a, b = shift.as_integer_ratio()
        rad = rem*b*b/sq[i]
        bound = math.isqrt(rad.numerator//rad.denominator)
        for k in range(-((bound+a)//b), (bound-a)//b+1):
            coef[i] = k
            yield from visit(i-1, rem-(k+shift)**2*sq[i])
    return sorted(visit(2, Fraction(cap)))


def crt(vals, primes):
    C = math.prod(primes)
    return sum((C//p)*pow(C//p, -1, p)*v for p,v in zip(primes, vals)) % C


def isprime(n):
    return n >= 2 and all(n%d for d in range(2, math.isqrt(n)+1))


def channel(N, kappa, L, U, primes):
    C = L*U
    assert math.prod(primes) == C and len(set(primes)) == len(primes)
    assert (U-L)%N == 0 and math.isqrt((U-L)//N)**2 == (U-L)//N
    h = L % N
    roots = [pow((kappa*N) % p, (p+1)//4, p) for p in primes]
    assert all(p%4==3 and (v*v-kappa*N)%p==0 for p,v in zip(primes,roots))
    assert (h*h-C)%N == 0
    cap = 2*N*C
    rows = []
    for signs in itertools.product([1,-1],repeat=len(primes)):
        v = crt([sgn*r for sgn,r in zip(signs,roots)],primes)
        # For odd NC, parity on the lattice is E+W+D == 0 mod 2.
        xw, xd = (N*pow(N,-1,C)*v)%(N*C), (C*pow(C,-1,N)*h)%(N*C)
        basis = [(2*N*C,0,0),(xw+(1-xw%2)*N*C,1,0),(xd+(1-xd%2)*N*C,0,1)]
        found = short_vectors(basis,(1,N,C),cap)
        witnesses = []
        for E,W,D in found:
            Q = E*E-kappa*N*W*W-C*D*D
            G = E*E+N*W*W+C*D*D
            assert G <= cap and Q%(2*N*C) == 0 and (E-v*W)%C==0 and (E-h*D)%N==0
            if Q == 0:
                g = math.gcd(E,W,D)
                witnesses.append(dict(E=E,W=W,D=D,G=G,content=g,native_gcd=math.gcd(D,N),
                                      normalized_native_gcd=math.gcd(D//g,N)))
        assert witnesses
        rows.append(dict(signs=signs,helper_root=v,raw_vector_count_up_to_sign=len(found),
                         witnesses=witnesses))
    return dict(L=L,U=U,C=C,N=N,kappa=kappa,reference_native_root=h,helper_primes=primes,
                positive_helper_roots=roots,hermite_bound=cap,by_orientation=rows)


def main(path):
    source = Path(path).read_bytes()
    sha = hashlib.sha256(source).hexdigest()
    assert sha == '3a67de54c85af7eefcf15f8a39bf6fe50ada2026e9d910b46deb074f77abdc43'
    panel = next(p for p in json.loads(source)['panels'] if p['N']==4087)
    rect = next(r for r in panel['six_prime_rectangles']
                if r['outcome']=='solved_no_proper_gcd')
    N = panel['N']
    kappa, = set(rect['colors'])
    primes = rect['primes']
    assert all(isprime(p) and p%8==3 and math.gcd(p,N)==1 and
               pow(N%p,(p-1)//2,p)==kappa%p for p in primes)
    L, B, R, U, H, V = primes
    assert B-L==R-B==H-U==V-H==72*rect['s']**2
    assert U-L==H-B==V-R==144*N*rect['v']**2
    channels = {key:channel(N,kappa,l,u,[l,u]) for key,l,u in
                [('left',L,U),('center',B,H),('right',R,V)]}
    channels['crossed'] = channel(N,kappa,L*V,R*U,[L,R,U,V])
    return dict(input_sha256=sha,rectangle=rect,channels=channels,
                all_signs='overall vector sign identifies opposites; -h is obtained by negating E and W')
if __name__ == '__main__':
    print(json.dumps(main(sys.argv[1]), indent=2))
