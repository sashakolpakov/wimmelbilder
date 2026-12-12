"""Finite public Boolean modular-polynomial source and verified reader.

The source pays for the explicit tables. The reader receives only n and a
Boolean callable; Python object privacy is not a security boundary.
"""
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import re

BASE = Path(__file__).resolve().parent
LEVELS = (2, 3, 5, 7, 11, 13)
ENTRY = re.compile(r"\[(\d+),(\d+)\]\s+(-?\d+)")


def load_tables():
    inventory = json.loads((BASE / "tables.json").read_text())
    tables = {}
    for level in LEVELS:
        data = (BASE / "coefficients" / f"phi_j_{level}.txt").read_bytes()
        assert sha256(data).hexdigest() == inventory[str(level)]["sha256"]
        terms = []
        seen = set()
        for line in data.decode("ascii").splitlines():
            match = ENTRY.fullmatch(line)
            if match is None:
                raise ValueError("invalid coefficient line")
            i, j, c = map(int, match.groups())
            assert i >= j and c and (i, j) not in seen
            seen.add((i, j))
            terms.append((i, j, c))
        assert max(i for i, j, c in terms) == level + 1
        assert (level + 1, 0, 1) in terms
        tables[level] = tuple(terms)
    return tables


def symmetric_value(terms, trace, norm, modulus):
    """Exact integer symmetric evaluation, without any native factor."""
    degree = max(i for i, j, c in terms)
    sums = [2 % modulus, trace % modulus]
    powers = [1]
    for k in range(1, degree + 1):
        powers.append(powers[-1] * norm % modulus)
        if k >= 2:
            sums.append((trace * sums[-1] - norm * sums[-2]) % modulus)
    return sum(c * powers[j] * (1 if i == j else sums[i-j])
               for i, j, c in terms) % modulus


def make_boolean_sources(n, a, rows, tables, sizes=(1, 4, 8)):
    """Return Boolean callables; no gcd or polynomial values leave them.

    A common eight-row panel is reused for the three prescribed prefixes.
    There is no factorization argument or factor lookup on this branch.
    """
    if n < 3 or n % 2 == 0 or gcd(a, n) != 1:
        raise ValueError("require odd n and a unit")
    cumulative = []
    for u, v in rows:
        product = 1
        values = []
        for level in LEVELS:
            product = product * symmetric_value(
                tables[level], 2*u, u*u-a*v*v, n) % n
            values.append(product)
        cumulative.append(values)
    sources = {}
    for h in sizes:
        if not 1 <= h <= len(rows):
            raise ValueError("invalid row prefix")
        bits = tuple(gcd(n, *(row[index] for row in cumulative[:h])) > 1
                     for index in range(len(LEVELS)))
        def oracle(bound, bits=bits):
            if type(bound) is not int or not 1 <= bound <= LEVELS[-1]:
                raise ValueError("finite source only supports integer B in [1,13]")
            count = sum(level <= bound for level in LEVELS)
            return False if count == 0 else bits[count-1]
        sources[h] = oracle
    return sources


def threshold_divisor(n, oracle):
    """Binary-search the public level list, then verify only that threshold."""
    def ask(bound):
        result = oracle(bound)
        if type(result) is not bool:
            raise TypeError("source must disclose only a Boolean")
        return result
    if not ask(LEVELS[-1]):
        return None
    lo, hi = -1, len(LEVELS)-1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if ask(LEVELS[mid]):
            hi = mid
        else:
            lo = mid
    candidate = LEVELS[hi]
    return candidate if 1 < candidate < n and n % candidate == 0 else None


def draw_panel(n, rng, size=8, fixed_a=None):
    if fixed_a is None:
        while True:
            a = rng.randrange(n)
            if gcd(a, n) == 1:
                break
    else:
        a = fixed_a
        assert gcd(a, n) == 1
    return a, [(rng.randrange(n), rng.randrange(n)) for _ in range(size)]
