"""Six public rounded witnesses on the archived 161-bit wide front.

At each band's one-third and two-thirds point take the next acceptable prime.
Compare the public result to the exact cutoff only at the grading stage.
"""
import json
from fractions import Fraction
from math import gcd, isqrt, prod

from flint import fmpz

NATIVE = 1461501637330902918216127097251756783122010869763
FRONT = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 14549, 198084043, 7047883)
BANDS = ((80, 85), (160, 170), (320, 340))


def public_witness(n, primes, ell):
    ds = [1]
    for prime in primes:
        ds += [d*prime for d in ds]
    a = max(d for d in ds if d <= n.bit_length()**4)
    assert 26*a >= 25*n.bit_length()**4
    k = prod(primes)*ell
    u = 2*isqrt(a*a*n//(4*k))+1
    v = 2*(n//(2*u))+1
    X, Y = (k//a)*u, a*v
    assert X % 2 == Y % 2 == 1 and X*Y == k*u*v
    assert 0 < abs(u*v-n) <= u and gcd(X*Y,n) == 1
    return a, u, v, X, Y, ds


def run():
    n = NATIVE
    D = prod(FRONT)
    C = n*D
    rows = []
    for lo, hi in BANDS:
        for j in [1, 2]:
            target = Fraction(((3-j)*lo+j*hi)*n,3000*D)
            ell = -(-target.numerator//target.denominator)
            while not fmpz(ell).is_prime() or gcd(ell,C)>1:
                ell += 1
            assert lo*n <= 1000*D*ell <= hi*n
            a,u,v,X,Y,ds = public_witness(n, FRONT, ell)
            # Held separately from constructing the witness.
            p, q = 1208925819614629174706411, 1208925819614629174716233
            assert p*q == n
            F = min(d*g*ell+C//(d*g) for d in ds for g in (1,p,q,n))
            delta = (F-X-Y)//2
            assert F % 2 == 0 and X+Y < 2*n
            rows.append(dict(band=[lo,hi],ell=ell,public_divisor=a,
                             native_operands=[u,v],native_residual=u*v-n,
                             relaxed_pair=[X,Y],exact_cutoff=F//2,
                             undercut=delta,
                             exceeds_tolerance=(delta>0 and delta**4>n**3)))
    print(json.dumps(dict(n=n,D=D,rows=rows),indent=2,sort_keys=True))


if __name__ == '__main__':
    run()
