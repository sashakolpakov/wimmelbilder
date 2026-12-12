"""Exhaustive comparison of common ranks with independent base-c digits."""
from math import isqrt
import json


def last_gap(modulus):
    factors = {d for k in range(1, isqrt(modulus) + 1) if modulus % k == 0
               for d in (k, modulus // k)}
    return max(factors - {modulus}), modulus


def main():
    cases = cells = 0
    for n in (25, 35, 49, 77, 125, 175):
        q, _ = last_gap(n)
        for c in (n, 11, 17):
            lo, hi = last_gap(c * n)
            assert (lo, hi) == (c * q, c * n)
            fine = c * (n - q)
            observed = set()
            for rank in range(fine):
                x1 = q + rank * (n - q) // fine
                xc = lo + rank * (hi - lo) // fine
                pair = (x1, xc)
                assert pair not in observed
                observed.add(pair)
            expected = {(x, c * x + j) for x in range(q, n) for j in range(c)}
            assert observed == expected and len(observed) == fine
            cases += 1
            cells += fine
    print(json.dumps({"configurations": cases, "fine_rank_cells": cells}, sort_keys=True))


if __name__ == "__main__":
    main()
