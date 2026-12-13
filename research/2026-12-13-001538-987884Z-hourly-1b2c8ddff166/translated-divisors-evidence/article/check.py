from cmath import exp
from itertools import combinations, product
from math import gcd, log, pi, prod
import json


def divisor_vanishes(word, primes):
    if sum(value for _, value in word):
        return False
    for p in primes:
        coefficients = {}
        for a, value in word:
            for root in (a % p, (a + 1) % p):
                coefficients[root] = coefficients.get(root, 0) + value
        if any(coefficients.values()):
            return False
    return True


def recovered_divisors(labels, n):
    divisors = {gcd(a - b, n) for a, b in combinations(labels, 2)}
    return divisors - {1, n}


def rectangles(p, q):
    n = p * q
    grid = {(a % p, a % q): a for a in range(n)}
    for i, k in combinations(range(p), 2):
        for j, l in combinations(range(q), 2):
            for s in (-1, 1):
                yield tuple(sorted([(grid[i, j], s), (grid[k, l], s),
                                    (grid[i, l], -s), (grid[k, j], -s)]))


def check_two(primes):
    p, q = primes
    n = p * q
    words = set(rectangles(p, q))
    assert len(words) == n * (p - 1) * (q - 1) // 2
    for word in words:
        assert divisor_vanishes(word, primes)
        assert recovered_divisors([a for a, _ in word], n) == set(primes)
    anchors = sorted({tuple(a for a, _ in word) for word in words
                      if (0, 1) in word and (1, 1) in word})
    assert len(anchors) == 1

    def character(t, m):
        return exp(2j * pi * (t % m) / m)

    roots = [a for a in range(n) if a * (a - 1) % n == 0]
    shell = [log(abs(sum(character(2 * a * k, n) for a in roots)))
             for k in range(n)]
    residual = max(abs(sum(shell[a] * character(-a * h, n) for a in range(n)) / n)
                   for h in range(1, n) if gcd(h, n) == 1)
    local_error = max(abs(shell[k] - log(abs(1 + character(2*k*pow(q, -1, p), p)))
                          - log(abs(1 + character(2*k*pow(p, -1, q), q)))) for k in range(n))
    assert residual < 1e-10 and local_error < 1e-10
    # Bucket tolerances so last-bit variation across libm implementations is immaterial.
    return {"n": n, "signed_rectangles": len(words), "anchor_support": anchors[0],
            "proper_gcds_for_every_word": list(primes),
            "fourier_residual_below_1e-10": residual < 1e-10,
            "log_factorization_error_below_1e-10": local_error < 1e-10}


def check_norm_four():
    n = 15
    checked = 0
    found = set()
    for length in range(1, 5):
        for labels in combinations(range(n), length):
            for signs in product((-1, 1), repeat=length):
                word = tuple(zip(labels, signs))
                checked += 1
                if divisor_vanishes(word, (3, 5)):
                    found.add(word)
    for a in range(n):
        for c in (-2, 2):
            checked += 1
            assert not divisor_vanishes(((a, c),), (3, 5))
    assert found == set(rectangles(3, 5))
    return {"tested": checked, "nonzero_relations": len(found)}


def check_squarefree(primes):
    n = prod(primes)
    pairs = [(u, v) for u, v in combinations(range(2, n), 2)
             if divisor_vanishes(((0, 1), (1, 1), (u, -1), (v, -1)), primes)]
    expected = {(u, (1-u) % n) for u in range(2, n)
                if u*(u-1) % n == 0 and u < (1-u) % n}
    assert set(pairs) == expected and len(pairs) == 2**(len(primes)-1)-1
    return {"n": n, "tested_pairs": (n-2)*(n-3)//2, "completions": pairs}


if __name__ == "__main__":
    print(json.dumps({"two_prime_cases": [check_two(z) for z in
                      [(3, 5), (3, 7), (5, 7), (5, 11), (7, 11)]],
                      "exhaustive_n15": check_norm_four(),
                      "squarefree_cases": [check_squarefree(z) for z in
                                           [(3, 5, 7), (3, 5, 7, 11)]]},
                     indent=2, sort_keys=True))
