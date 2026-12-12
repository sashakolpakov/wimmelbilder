from fractions import Fraction as F
from math import prod
import json
from sympy import Matrix, Poly, Rational, symbols

X = symbols("X")


def experiment(factors):
    n = prod(factors)
    primes = set(factors)
    L = (2*n - 1).bit_length()
    H = 80*L
    grid = 2**(110*L)
    entries = []
    for j in range(2*L+1):
        h = H+j
        mass = F(1)
        for p in primes:
            upsilon = F(2*p-1, p)
            amplitude = F((p-2)*(p-1)**2, p*p)
            mass *= 1 - amplitude/(upsilon**h+p-2)
        tick = round(grid*mass)
        entries.append(Rational((grid-tick)*2**h, grid))
    rank = 0
    for r in range(1, L+1):
        matrix = Matrix(r, r, lambda i,j: entries[i+j])
        shifted = matrix - Rational(1,n**11)*Matrix.eye(r)
        # Consecutive leading principal matrices have already been tested.
        if shifted.det() <= 0:
            break
        rank = r
    matrix = Matrix(rank, rank, lambda i,j: entries[i+j])
    approx = matrix.inv()*Matrix([-entries[rank+i] for i in range(rank)])
    coefficients = [F(int(c.p),int(c.q)).limit_denominator(n*n) for c in approx]
    recovered = Poly(X**rank + sum(c*X**i for i,c in enumerate(coefficients)),X).ground_roots()
    bases = sorted(root/(2*(root-1)) for root in recovered)
    assert rank == len(bases) == len(primes)
    assert bases == sorted(primes)
    return dict(n=n, rank=rank, H=H, recovered=list(map(int,bases)))


if __name__ == "__main__":
    fixtures = [(3,), (3,)*5, (5,7), (7,7,11,13,13), (3,5,7,11,13),
                (17,65537), (101,103,107)]
    print(json.dumps([experiment(f) for f in fixtures],sort_keys=True,indent=2))
