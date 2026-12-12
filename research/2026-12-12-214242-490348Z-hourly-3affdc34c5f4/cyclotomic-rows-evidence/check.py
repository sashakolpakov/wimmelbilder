from collections import Counter
from itertools import combinations
from math import gcd, isqrt
import json
from flint import fmpz_poly, fmpz_mod_poly_ctx

LEVELS = [4, 5, 7, 8, 9, 12]

def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))

def public_gcd(n, m):
    integer_polynomial = fmpz_poly.cyclotomic(m)
    ring = fmpz_mod_poly_ctx(n)
    z = ring.gen()
    modulus = ring(integer_polynomial.coeffs())
    defect = pow(z + 1, n, modulus) - 1 - pow(z, n, modulus)
    integral = fmpz_poly([int(value) for value in defect.coeffs()])
    return gcd(n, int(integer_polynomial.resultant(integral)))

def ground_truth(p, n, m):
    ring = fmpz_mod_poly_ctx(p)
    z = ring.gen()
    modulus = ring(fmpz_poly.cyclotomic(m).coeffs())
    # Frobenius of the cofactor's power, with the primitive ring reindexed by p.
    y = pow(z, p, modulus)
    cofactor = n // p
    defect = pow(1 + y, cofactor, modulus) - 1 - pow(y, cofactor, modulus)
    return int(modulus.gcd(defect).degree()) > 0

def census(x):
    primes = [p for p in range(x, 2*x) if prime(p)]
    totals = {m: Counter() for m in LEVELS}
    union = rescued = 0
    hits = []
    for p, q in combinations(primes, 2):
        n = p * q
        local_hits = []
        for m in LEVELS:
            assert n % m and gcd(m, n) == 1
            divisor = public_gcd(n, m)
            expected = (p if ground_truth(p, n, m) else 1) * (q if ground_truth(q, n, m) else 1)
            assert divisor == expected
            totals[m]['unit' if divisor == 1 else 'total' if divisor == n else 'proper'] += 1
            if 1 < divisor < n:
                local_hits.append([m,divisor])
        if local_hits:
            union += 1
            fermat = gcd(pow(2, n, n) - 2, n)
            rescued += fermat in (1, n)
            hits.append([n,fermat,local_hits])
    return dict(inputs=len(primes)*(len(primes)-1)//2, primes=len(primes),
                totals=totals, union=union, new_over_base_two=rescued, successful_records=hits)

if __name__ == '__main__':
    print(json.dumps({x:census(x) for x in (128,256)},indent=2,sort_keys=True))
