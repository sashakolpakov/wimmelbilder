"""Finite witnesses for the ramified-signature obstruction; Python standard library.

The prime inputs in this small census are declared. The last three steps constructing
the witness radicand and its native root only use N and the preselected product R.
"""
from math import gcd, isqrt, prod
import json


def primes_after(n, count):
    out = []
    for k in range(n, n+10000):
        if all(k % d for d in range(2, isqrt(k)+1)):
            out.append(k)
            if len(out) == count:
                return out
    raise ArithmeticError('insufficient prime search range')


def sign(n, p):
    assert n%p
    return 1 if pow(n%p, (p-1)//2, p) == 1 else -1


def example(primes, K, start, exact_haar):
    R = prod(primes)
    witnesses = primes_after(start, 100)
    for p in witnesses:
        for q in witnesses:
            if q <= p:
                continue
            N = p*q
            blocked = {}
            for k in range(-K, K+1):
                if not k:
                    continue
                blocked[k] = next((r for r in primes if k%r and sign(k*N,r)<0),None)
            if all(blocked.values()):
                break
        else:
            continue
        break
    else:
        raise ValueError('no certificate in the prime menu')
    j = isqrt(N//R)+1
    Z = (R*j)**2-R*N
    assert 0<Z<N and gcd(Z,N)==1 and all(Z % r == 0 and (Z//r) % r for r in primes)
    assert isqrt(Z)**2 != Z
    assert pow(R*j,2,N) == Z
    answer={'p':p,'q':q,'N':N,'ramified':primes,'K':K,'root':R*j,'radicand':Z,
            'planted_multiplier':R,'ramified_witness_for_each_signed_k':blocked}
    if exact_haar:
        squares = 0
        ordinary = 0
        for z in range(R,N,R):
            if gcd(z,N)==1 and sign(z,p)==sign(z,q)==1:
                squares += 1
                ordinary += isqrt(z)**2 == z
        answer.update({'unit_square_population':(p-1)*(q-1)//4,
                       'haar_classes_divisible_by_R':squares,
                       'among_them_ordinary_integer_squares':ordinary})
    return answer


if __name__ == '__main__':
    print(json.dumps([example([3,5,7],1,5000,True),
                      example([3,5,7,11,13,17],8,600000000,False)],indent=2))
