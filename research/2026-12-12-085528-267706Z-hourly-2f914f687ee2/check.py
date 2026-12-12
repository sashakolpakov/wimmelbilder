"""Exhaustive count for the predeclared small rings and unit targets."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, gcd, prod
import json


def local_likelihood(p, value, target=1):
    if value % p == 0:
        return 1
    return 2 * int(pow(target * value % p, (p - 1) // 2, p) == 1)


def block(p, visits):
    return Q(1) if visits == 0 else Q(1 + (p - 1) * 2 ** (visits - 1), p)


def polynomial_values(n, coeff, addresses):
    def evaluate(x):
        y = 1
        for a in coeff:
            y = (y * x + a) % n
        return y
    return [evaluate(x) for x in addresses]


def coefficient_weights(n, primes, k):
    fresh = [Q(0)] * (k + 1)
    binary = fresh.copy()
    for coeff in product(range(n), repeat=k):
        values = polynomial_values(n, coeff, range(n))
        weights = [prod(local_likelihood(p, y) for p in primes) for y in values]
        mean = Q(sum(weights), n)
        for h in range(k + 1):
            fresh[h] += weights[0] ** h * mean ** (k - h)
            binary[h] += weights[0] ** h * weights[1] ** (k - h)
    return [[z / n**k for z in row] for row in (fresh, binary)]


def egf(p, k, h):
    m = k - h
    c = [block(p, h + j) / factorial(j) for j in range(m + 1)]
    other = [block(p, j) / factorial(j) for j in range(m + 1)]
    for _ in range(p - 1):
        c = [sum(c[i] * other[j-i] for i in range(j+1)) for j in range(m + 1)]
    return c[m] * Q(factorial(m), p**m)


def normalized(weights, lam):
    from math import comb
    k = len(weights) - 1
    w = [comb(k, i) * lam ** i * (1-lam) ** (k-i) * t
         for i,t in enumerate(weights)]
    return [t/sum(w) for t in w]


def witness(p, target):
    # Actual successful square/fill likelihoods in ordinary prior units.
    zero_weight = Q(0)
    total = Q(0)
    equal = Q(0)
    for z, u, v in product(range(p), range(1,p), range(1,p)):
        if z:
            mass = int(z*u*u % p == 1 and z*v*v % p == target)
        else:
            mass = Q(1, (p-1)**2)
            zero_weight += mass
        total += mass
        if u == v:
            equal += mass
    pure = local_likelihood(p, 1, target) == 2
    theta = Q(1, 2*p-1) if pure else Q(1)
    assert zero_weight / total == theta
    if target == 1:
        assert equal / total == (1-theta)/2 + theta/(p-1)


def main():
    configurations = 0
    local_counts = ring_counts = 0
    for p in (3, 5, 7):
        for k in (2, 3, 4):
            fresh, binary = coefficient_weights(p, [p], k)
            configurations += p ** k
            for h in range(k + 1):
                assert fresh[h] == egf(p,k,h)
                assert binary[h] == block(p,h) * block(p,k-h)
                local_counts += 2
        for target in range(1, p):
            witness(p, target)
    for n, primes in ((15,(3,5)),(21,(3,7))):
        k = 3
        rows = coefficient_weights(n,primes,k)
        configurations += n**k
        hypotheses = [[prod(egf(p,k,h) for p in primes) for h in range(k+1)],
                      [prod(block(p,h)*block(p,k-h) for p in primes) for h in range(k+1)]]
        for actual, predicted in zip(rows,hypotheses):
            assert actual == predicted
            ring_counts += len(actual)
            for lam in (Q(1,2), Q(1,3)):
                assert normalized(actual,lam) == normalized(predicted,lam)
    roots = {n:sum(1 for x in range(n) if x*x % n == 1) for n in (15,21,25,45,77)}
    assert list(roots.values()) == [4,4,2,4,4]
    print(json.dumps({"enumerated_monic_vectors":configurations,
                      "local_likelihood_equalities":local_counts,
                      "global_likelihood_equalities":ring_counts,
                      "normalized_mask_laws":8,
                      "prime_target_checks":12,
                      "roots_of_one":roots}, indent=2, sort_keys=True))

if __name__ == "__main__":
    main()
