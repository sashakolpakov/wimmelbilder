"""Compare root-blind congruence enumeration and exhaustive Pell windows on Haar square residues."""
import argparse
import json
from math import gcd, isqrt
from pathlib import Path


def check(left_prime, right_prime, max_norm, cutoff):
    modulus = left_prime * right_prime
    squares = sorted({a * a % modulus for a in range(1, modulus) if gcd(a, modulus) == 1})
    square_set = set(squares)
    reference = set()
    for z in squares:
        for n in range(1, cutoff + 1):
            bottom = max(0, z * n * n - max_norm * modulus)
            top = z * n * n + max_norm * modulus
            low_m = isqrt(max(0, bottom - 1)) + 1 if bottom else 0
            for m in range(low_m, isqrt(top) + 1):
                difference = m * m - z * n * n
                if gcd(m, n) == 1 and difference % modulus == 0:
                    reference.add((z, m, n, difference // modulus))
    computed = {(m * m, m, 1, 0) for m in range(1, isqrt(modulus - 1) + 1) if m * m in square_set}
    residue_bound = 0
    visited = 0
    for k in range(-max_norm, max_norm + 1):
        if k == 0:
            continue
        for n in range(1, cutoff + 1):
            if gcd(n, k * modulus) != 1:
                continue
            n_squared = n * n
            residues = [r for r in range(n_squared) if (r * r - k * modulus) % n_squared == 0]
            upper_m = isqrt((modulus - 1) * n_squared + max_norm * modulus)
            divisors = sum(n % d == 0 for d in range(1, n + 1))
            assert len(residues) <= 2 * divisors
            residue_bound += 2 * divisors * (1 + upper_m // n_squared)
            for r in residues:
                for m in range(r, upper_m + 1, n_squared):
                    z = (m * m - k * modulus) // n_squared
                    visited += 1
                    if z in square_set:
                        computed.add((z, m, n, k))
    assert computed == reference
    assert len(computed) <= residue_bound + isqrt(modulus - 1)
    represented = {z for z, m, n, k in computed}
    return {
        "N": modulus, "K": max_norm, "V": cutoff, "square_population": len(squares),
        "distinct_square_hits": len(represented), "distinct_solution_count_nonnegative_m": len(computed),
        "nonzero_norm_candidates_before_range_and_square_tests": visited,
        "rigorous_candidate_bound_including_zero_norm": residue_bound + isqrt(modulus - 1)
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = [check(p,q,k,v) for p,q in [(11,13),(19,23),(37,41),(61,67)]
            for k,v in [(1,5),(2,15),(3,24)]]
    args.output.write_text(json.dumps({"method":"Independent exhaustive arithmetic, finite fixtures only", "rows":rows}, indent=2) + "\n")


if __name__ == "__main__":
    main()
