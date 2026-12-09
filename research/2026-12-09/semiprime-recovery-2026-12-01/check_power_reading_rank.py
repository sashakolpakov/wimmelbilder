"""Check additive-defect matrix ranks on two fixed toy inputs.

Run with python3 check_power_reading_rank.py. The public run uses only N, M,
the column count and a fixed random seed. The subsequent prime-field reference
uses the known factors and independently reduces the exponent in each field.
"""

from math import gcd
from random import Random


def defect_matrix(modulus, exponent, rows, shifts):
    row_powers = [pow(x, exponent, modulus) for x in rows]
    shift_powers = [pow(y, exponent, modulus) for y in shifts]
    return [[(pow(x + y, exponent, modulus) - xp - yp) % modulus
             for y, yp in zip(shifts, shift_powers)]
            for x, xp in zip(rows, row_powers)]


def public_scan(n, exponent, r, seed):
    """Pay for all entries, then stop at a nonunit pivot or at exhaustion."""
    rng = Random(seed)
    shifts = list(range(1, r + 1))
    rows = [-y for y in shifts] + [rng.randrange(n) for _ in range(r)]
    matrix = defect_matrix(n, exponent, rows, shifts)
    paid_entries = len(rows) * len(shifts)
    pivots = 0
    for col in range(r):
        selected = next((i for i in range(pivots, len(rows)) if matrix[i][col]), None)
        if selected is None:
            continue
        lead = matrix[selected][col]
        divisor = gcd(lead, n)
        if divisor != 1:
            return divisor, pivots, paid_entries, rows, shifts
        matrix[pivots], matrix[selected] = matrix[selected], matrix[pivots]
        pivot_row = matrix[pivots]
        inverse = pow(lead, -1, n)
        for row in matrix[pivots + 1:]:
            scale = row[col] * inverse % n
            if scale:
                for j in range(col, r):
                    row[j] = (row[j] - scale * pivot_row[j]) % n
        pivots += 1
    return None, pivots, paid_entries, rows, shifts


def reference_rank(prime, exponent, rows, shifts):
    """Compute the numerical rank by incremental row-basis insertion in F_p."""
    degree = 1 + (exponent - 1) % (prime - 1)
    basis = {}
    for row in defect_matrix(prime, degree, rows, shifts):
        for col in range(len(row)):
            lead = row[col]
            if not lead:
                continue
            if col not in basis:
                inv = pow(lead, -1, prime)
                basis[col] = [v * inv % prime for v in row]
                break
            row = [(v - lead * w) % prime for v, w in zip(row, basis[col])]
    return len(basis)


def check(n, r, p, q):
    assert p * q == n
    for exponent in (n, 5):
        divisor, pivots, entries, rows, shifts = public_scan(n, exponent, r, seed=20261205)
        ranks = tuple(reference_rank(l, exponent, rows, shifts) for l in (p, q))
        expected = tuple(min(r, (exponent - 1) % (l - 1)) for l in (p, q))
        assert ranks == expected, (n, exponent, ranks, expected)
        if divisor is None:
            assert ranks == (pivots, pivots)
        else:
            assert 1 < divisor < n and n % divisor == 0
        if exponent == n:
            assert ranks[0] != ranks[1] and divisor is not None
        print(f"N={n} M={exponent} r={r} rows={len(rows)} entries={entries} "
              f"powers={entries + len(rows) + len(shifts)} unit_pivots={pivots} "
              f"divisor={divisor} ranks_mod_{p}_{q}={ranks}")


if __name__ == '__main__':
    check(14039, 39, 101, 139)
    check(67591, 7, 257, 263)
