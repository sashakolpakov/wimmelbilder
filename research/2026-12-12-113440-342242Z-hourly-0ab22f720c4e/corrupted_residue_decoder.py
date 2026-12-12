"""Replay with Python 3 and python-flint. The hidden totient enters only the fixtures."""
import json
from math import ceil, gcd, log2, prod, sqrt

from flint import fmpz_mat, fmpz_poly


def primes_in_band(low, high):
    prime = [True]*(high+1)
    prime[0] = prime[1] = False
    for p in range(2, int(sqrt(high))+1):
        if prime[p]:
            for multiple in range(p*p, high+1, p):
                prime[multiple] = False
    return [p for p in range(low,high+1) if prime[p]]


def factor_with_root(n, candidate):
    if candidate <= 0:
        return None
    odd = candidate
    while odd % 2 == 0:
        odd //= 2
    # Deterministic small bases for this replay.
    for base in range(2,10):
        z = pow(base,odd,n)
        exponent = odd
        while exponent <= candidate:
            divisor = gcd(z-1,n)
            if 1 < divisor < n:
                return divisor
            z = z*z % n
            exponent *= 2
    return None


def decode_pairs(n, lists):
    modulus = 1
    constant = linear = 0
    for p, pair in lists:
        u, v = pair
        inv = pow(modulus,-1,p)
        constant += modulus * (((u*v-constant)*inv) % p)
        linear += modulus * (((-u-v-linear)*inv) % p)
        modulus *= p
    A = log2(2*n)
    B = 2*log2(modulus)
    dimension = 1+ceil(sqrt(2*B/A))
    scales = [n**i for i in range(dimension)]
    rows = [[0]*dimension for _ in range(dimension)]
    rows[0][0] = modulus
    rows[1][1] = modulus*n
    for i in range(2,dimension):
        rows[i][i-2] = constant*scales[i-2]
        rows[i][i-1] = linear*scales[i-1]
        rows[i][i] = scales[i]
    reduced = fmpz_mat(rows).lll()
    coeffs = []
    for i, scale in enumerate(scales):
        entry = int(reduced[0,i])
        assert entry % scale == 0
        coeffs.append(entry//scale)
    polynomial = fmpz_poly(coeffs)
    possible = sorted(int(r) for r,_ in polynomial.roots() if 1 <= r <= n)
    found = [(r,factor_with_root(n,r)) for r in possible]
    return dimension, found


def main():
    primes = primes_in_band(4096,8192)
    results = []
    for n in (143,391,1575,11413,47053):
        phi_fixture = sum(gcd(t,n)==1 for t in range(n))
        lists = []
        for i,p in enumerate(primes):
            a = phi_fixture % p
            wrong = ((a+i+1)%p,(a+i+2)%p)
            assert a not in wrong and wrong[0]!=wrong[1]
            pair = ((a,wrong[0]) if i%2==0 else (wrong[0],a)) if i%3==0 else wrong
            lists.append((p,pair))
        good = [p for p,pair in lists if phi_fixture % p in pair]
        # Exact sufficient comparison via integer upper/lower log bounds.
        lower = prod(good).bit_length()-1
        B_upper = 2*prod(primes).bit_length()
        A_upper = (2*n).bit_length()
        assert lower**2 > 16*A_upper*B_upper
        dim, found = decode_pairs(n,lists)
        assert any(root==phi_fixture and div and n%div==0 for root,div in found)
        results.append({"input":n,"auxiliary_primes":len(primes),"correct_lists":len(good),
                        "dimension":dim,"roots_and_verified_splits":found})
    print(json.dumps(results,indent=2))


if __name__ == "__main__":
    main()
