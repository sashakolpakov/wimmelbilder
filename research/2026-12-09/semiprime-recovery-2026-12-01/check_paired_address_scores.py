"""Exhaustive finite checks of paired-address scores on two toy moduli.

Run with python3 check_paired_address_scores.py. Every score uses only N.
For the reference sector partition we explicitly tabulate unit squares mod N.
The comparison enumerates all eligible pairs and reports ordered counts.
"""

from collections import Counter
from itertools import product
from math import gcd

from collect_registered_grid_readings import jacobi


def unit_squares(n):
    return {r * r % n for r in range(n) if gcd(r, n) == 1}


def same_sector(x, y, n, squares):
    # For units, y/x and xy differ by a unit square, as do the shifted ratios.
    return x * y % n in squares and (x - 1) * (y - 1) % n in squares


def check_preimages():
    n = 77
    squares = unit_squares(n)
    half = pow(2, -1, n)
    patterns = {x: (jacobi(x * half, n), jacobi(x - 1, n))
                for x in range(n) if gcd(x * (x - 1) * (x - 2), n) == 1}
    permitted = {(x, y) for x, y in product(patterns, repeat=2)
                 if patterns[x] == patterns[y] and gcd(x - y, n) == 1}
    same = {(x, y) for x, y in permitted if same_sector(x, y, n, squares)}
    assert (len(permitted), len(same)) == (176, 16)
    for a in (4, 6):
        assert jacobi(a, n) == 1 and (a in squares) == (a == 4)
        total = Counter()
        for i, j in product(range(2), repeat=2):
            fixed = Counter()
            for u, v in product(range(n), repeat=2):
                first = a**i * u * u % n
                second = a**j * v * v % n
                if gcd(first - second, n) != 1:
                    continue
                x = (1 - second) * pow(first - second, -1, n) % n
                y = first * x % n
                if (x, y) in permitted:
                    fixed[x, y] += 1
            compatible = {(x, y) for x, y in permitted
                          if a**i * x * y % n in squares and
                          a**j * (x - 1) * (y - 1) % n in squares}
            assert fixed == Counter({pair: 16 for pair in compatible})
            total.update(fixed)
        support, count = (same, 64) if a == 4 else (permitted, 16)
        assert total == Counter({pair: count for pair in support})
        print(f"N={n} a={a} support={len(support)} "
              f"per-pair mass={count // 4}/{n}² (four equally likely twists)")


def chebyshev_address(x, n):
    """Return (1 + T_N(2x-1))/2 modulo N via adjacent Chebyshev values."""
    z = (2 * x - 1) % n
    lower, upper = 1, z
    for bit in bin(n)[2:]:
        middle = (2 * lower * upper - z) % n
        if bit == '1':
            lower, upper = middle, (2 * upper * upper - 1) % n
        else:
            lower, upper = (2 * lower * lower - 1) % n, middle
    return (1 + lower) * ((n + 1) // 2) % n


EXPECTED = {
    14039: (694, (112436, 473074), (5250, 14500),
            ((-5720, -12504, -10376), (-8, -102, 70), (3262, 11138, 1910))),
    67591: (3336, (2696788, 11042114), (21514, 85708),
            ((-17146, -21998, -46586), (1224, 1554, 3342), (38456, 136942, 16882))),
}


def check_scores(n):
    symbol = [jacobi(t, n) for t in range(n)]
    proper_gcd = [1 < gcd(t, n) < n for t in range(n)]
    x_to_n = [pow(t, n, n) for t in range(n)]
    half = (n + 1) // 2
    squares = unit_squares(n)
    addresses = []
    representatives = []
    for x in range(2, n, 5):
        if (symbol[x * half % n], symbol[x - 1]) != (1, -1) or not symbol[x - 2]:
            continue
        for sector, first in enumerate(representatives):
            if same_sector(x, first, n, squares):
                break
        else:
            sector = len(representatives)
            representatives.append(x)
        addresses.append((x, sector, chebyshev_address(x, n)))

    # Rows in each accumulator are across-sector and same-sector, respectively.
    # Entries count ordered pairs, sum F/C/D, and count proper gcds of F's argument.
    counts = [[0] * 5 for _ in range(2)]
    for i, (x, sector, cx) in enumerate(addresses):
        for j in range(i):
            y, other, cy = addresses[j]
            diff = x - y
            if not symbol[diff]:
                continue
            group = counts[sector == other]
            defect = (x_to_n[(x + y) % n] - x_to_n[x] - x_to_n[y]) % n
            group[0] += 2
            group[1] += 2 * symbol[defect]
            group[2] += 2 * symbol[diff * (cx - cy) % n]
            group[3] += 2 * symbol[(diff * diff + 1) % n]
            if proper_gcd[defect]:
                group[4] += 2

    same = counts[1]
    total = [a + b for a, b in zip(*counts)]
    scores = tuple((same[i], total[i], 4 * same[i] - total[i]) for i in (1, 2, 3))
    assert (len(addresses), (same[0], total[0]), (same[4], total[4]), scores) == EXPECTED[n]
    print(f"N={n} addresses={len(addresses)} ordered pairs (same, all)={same[0], total[0]}")
    for name, values in zip(('F', 'C', 'D'), scores):
        print(f"  {name} (same, all, 4*same-all)={values}")
    print(f"  F proper gcds (same, all)={same[4], total[4]}")


if __name__ == '__main__':
    check_preimages()
    for modulus in EXPECTED:
        check_scores(modulus)
