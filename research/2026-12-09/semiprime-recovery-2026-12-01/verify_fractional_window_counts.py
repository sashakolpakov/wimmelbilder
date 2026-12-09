"""Finite verification of the fractional-window count-sign reduction.

Run with python-flint installed. The small example counts square roots modulo
the entire semiprime. The larger examples use the GIVEN prime factors to form
local root tables and choose the favorable width B=floor(ell/2). These supply
validation data. Only the last frequency/CRT decoder receives N and profiles.
"""

import argparse
from math import gcd, isqrt

from flint import arb, ctx, fmpq, fmpz


def square_preimages(modulus):
    counts = [0] * modulus
    for s in range(modulus):
        counts[s * s % modulus] += 1
    return counts


def forward_box(values, width):
    """At y return sum_{i=0}^{width-1} values[y+i] on the circle."""
    size = len(values)
    if not 1 <= width <= size:
        raise ValueError("the verification expects a box no longer than its period")
    total = sum(values[:width])
    result = []
    for y, value in enumerate(values):
        result.append(total)
        total += values[(y + width) % size] - value
    return result


def triangle(values, width):
    twice = forward_box(forward_box(values, width), width)
    return [twice[(y - width + 1) % len(twice)] for y in range(len(twice))]


def find_dilation(positive, negative):
    """Find d with chi_positive(d)=+1 and chi_negative(d)=-1."""
    p, q = len(positive), len(negative)
    for d in range(2, p * q):
        if positive[d % p] == 2 and negative[d % q] == 0:
            return d
    raise AssertionError("no separating dilation")


def grid_primes(modulus, start):
    # Bound the reconstructed positive square using N alone.
    product = 1
    m = start
    while product <= modulus**2:
        if fmpz(m).is_prime() and gcd(m, modulus) == 1:
            yield m
            product *= m
        m += 2


def strongest_pair(signs):
    """Certify the unique conjugate pair beating every other bin, including DC."""
    m = len(signs)
    half = m // 2
    correlations = [
        sum(value * signs[(i + h) % m] for i, value in enumerate(signs))
        for h in range(half + 1)
    ]
    with ctx.workprec(128):
        cosine = [arb(fmpq(2 * j, m)).cos_pi() for j in range(m)]
        powers = []
        for k in range(half + 1):
            energy = arb(correlations[0])
            for h in range(1, half + 1):
                energy += (2 * correlations[h]) * cosine[h * k % m]
            powers.append(energy)
        # Midpoints select a candidate only. Interval comparisons prove it.
        winner = max(range(half + 1), key=lambda k: float(powers[k].mid()))
        if winner == 0 or not all(
            powers[winner] > other for k, other in enumerate(powers) if k != winner
        ):
            raise AssertionError(f"no certified unique strongest pair modulo {m}")
    return winner


def decode(modulus, profiles):
    """Recover a proper divisor using N and the supplied profiles only."""
    residue, product = 0, 1
    winners = {}
    for m, signs in profiles:
        h = strongest_pair(signs)
        winners[m] = h
        square = pow(pow(h, -1, m), 2, m)
        step = (square - residue) * pow(product, -1, m) % m
        residue += product * step
        product *= m
    if product <= modulus**2:
        raise AssertionError("short CRT modulus")
    root = isqrt(residue)
    factor = gcd(root, modulus)
    if root * root != residue or not 1 < factor < modulus:
        raise AssertionError("the positive CRT representative did not verify")
    return factor, residue, winners


def check_pair(p, q, *, brute):
    if min(p, q) < 5 or p == q or not all(fmpz(l).is_prime() for l in (p, q)):
        raise ValueError("supply distinct odd primes at least 5")
    modulus = p * q
    local = {l: square_preimages(l) for l in (p, q)}
    all_roots = square_preimages(modulus) if brute else None
    first = 7 if min(p, q) < 40000 else 257
    grids = list(grid_primes(modulus, first))

    for ell, other in ((p, q), (q, p)):
        d = find_dilation(local[ell], local[other])
        width = ell // 2
        character = [count - 1 for count in local[ell]]
        local_counts = triangle(character, width)  # B V_B, with no rounding
        if all_roots is not None:
            raw = [
                all_roots[x] + all_roots[d * x % modulus] - 2
                for x in range(modulus)
            ]
            if any(value != 2 * character[x % ell] for x, value in enumerate(raw)):
                raise AssertionError("full modular square count disagrees with CRT")
            # Direct triangular multiplicities, independent of the box recurrence.
            twice_counts = [
                sum((width - abs(h)) * raw[(y + h) % modulus]
                    for h in range(1 - width, width))
                for y in range(modulus)
            ]
            if any(v != 2 * local_counts[y % ell] for y, v in enumerate(twice_counts)):
                raise AssertionError("full triangular counts disagree with local table")
            counts = twice_counts
        else:
            counts = local_counts

        values = {}
        for m in grids:
            inverse = pow(m, -1, modulus)
            values[m] = [counts[(t * inverse % modulus) % len(counts)] for t in range(m)]
        zero_count = sum(row.count(0) for row in values.values())
        for tie in (1, -1, 0):
            profiles = [
                (m, [1 if z > 0 else -1 if z < 0 else tie for z in row])
                for m, row in values.items()
            ]
            factor, square, winners = decode(modulus, profiles)
            if (factor, square) != (ell, ell**2):
                raise AssertionError("decoded square or divisor differs from validation data")
            for m, h in winners.items():
                if h * ell % m not in (1, m - 1):
                    raise AssertionError("strongest pair is not the claimed frequency")
        print(
            f"{'full brute R' if brute else 'known-prime local tables'}: N={modulus}, "
            f"ell={ell} ({ell % 4} mod 4), d={d}, B={width}, "
            f"m={grids}, signs={sum(grids)}, ties={zero_count}, "
            f"all 257<=m<ell/100: {all(257 <= m and 100*m < ell for m in grids)}, "
            f"certified pairs={3*len(grids)}, CRT square={square}, factor={factor}"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--local-primes", type=int, nargs=2, default=(65537, 65539),
                        metavar=("P", "Q"), help="known primes for the local-table validation")
    args = parser.parse_args()
    check_pair(53, 59, brute=True)
    check_pair(*args.local_primes, brute=False)


if __name__ == "__main__":
    main()
