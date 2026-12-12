"""Conjugate evaluation of public classical modular polynomials."""
import argparse
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import re

BASE = Path(__file__).resolve().parent
PRIME_LEVELS = (2, 3, 5, 7, 11, 13)
ENTRY = re.compile(r"\[(\d+),(\d+)\]\s+(-?\d+)")

def read_coefficients(data):
    terms = {}
    for line in data.decode("ascii").splitlines():
        match = ENTRY.fullmatch(line)
        if match is None:
            raise ValueError("invalid coefficient line")
        i, j, coefficient = map(int, match.groups())
        if j > i or coefficient == 0 or (i, j) in terms:
            raise ValueError("invalid triangular coefficient")
        terms[i, j] = coefficient
    degree = max(i for i, j in terms)
    if terms.get((degree, 0)) != 1 or any(i == degree and j for i, j in terms):
        raise ValueError("table must be monic in both variables")
    return terms

def load_prime_tables():
    inventory = json.loads((BASE / "tables.json").read_text())
    result = {}
    for level in PRIME_LEVELS:
        data = (BASE / "coefficients" / f"phi_j_{level}.txt").read_bytes()
        if sha256(data).hexdigest() != inventory[str(level)]["sha256"]:
            raise ValueError("coefficient table does not match its provenance record")
        terms = read_coefficients(data)
        if max(i for i, j in terms) != level + 1:
            raise ValueError("invalid prime-level bidegree")
        result[level] = terms
    return result

def evaluate(terms, trace, norm, modulus):
    degree = max(i for i, j in terms)
    power_sums = [2, trace % modulus]
    norm_powers = [1]
    for k in range(1, degree + 1):
        norm_powers.append(norm_powers[-1] * norm % modulus)
        if k >= 2:
            power_sums.append((trace * power_sums[-1] - norm * power_sums[-2]) % modulus)
    total = 0
    for (i, j), c in terms.items():
        pair = 1 if i == j else power_sums[i-j]
        total = (total + (c % modulus) * norm_powers[j] * pair) % modulus
    return total

def contract(n, discriminant, a, b, bound, tables):
    if n < 2:
        raise ValueError("modulus must be at least 2")
    trace = 2 * a % n
    norm = (a*a - discriminant*b*b) % n
    scalar = 1
    values = []
    for level in PRIME_LEVELS:
        if level <= bound:
            value = evaluate(tables[level], trace, norm, n)
            values.append((level, value))
            scalar = scalar * value % n
    return {"scalar": scalar, "gcd": gcd(scalar,n), "levels": values}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("n", "discriminant", "a", "b", "bound"):
        parser.add_argument(arg,type=int)
    args = parser.parse_args()
    print(json.dumps(contract(args.n,args.discriminant,args.a,args.b,args.bound,load_prime_tables())))
