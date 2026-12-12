from math import gcd, isqrt
from random import Random
import json
from flint import fmpz, fmpz_mat


def build_records(p, n, B, C, rng):
    s = (p - 1) // 2
    pinv = pow(p, -1, C)
    labels = []
    for i in range(2):
        W = rng.randrange(s - 1) - rng.randrange(s)
        v = (-2 * W * pinv) % C
        labels.append((v * B) // C)
    return labels


def decode(n, B, b):
    basis = fmpz_mat([[1, 2*b[0]+1, 2*b[1]+1], [0, 2*B, 0], [0, 0, 2*B]])
    reduced = basis.lll(delta=.75, eta=.501)
    divisor = gcd(n, abs(int(reduced[0, 0])))
    return divisor if 1 < divisor < n else None


def main():
    rng = Random(980129)
    summary = []
    for p,q,r in [(101,103,107), (257,263,269), (1009,1013,1019),
                  (1009,1009,1013),(1009,1009,1009)]:
        n = p*q*r
        C = n**3 + 2
        while not fmpz(C).is_prime():
            C += 2
        B = 512*(isqrt(n-1)+1)
        success = sum(decode(n, B, build_records(p, n, B, C, rng)) is not None
                      for _ in range(128))
        summary.append(dict(n=n, C=C, B=B, trials=128, verified=success))
    print(json.dumps(summary,indent=2))


if __name__ == '__main__':
    main()
