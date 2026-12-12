"""Exact small-field arithmetic for the encoded-level test."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "coefficients"


def load(level):
    if level in (35, 55):
        compact = json.loads((DATA / f"phi_{level}-mod-{level}.json").read_text())
        return {(i, j): c for i, j, c in compact["nonzero triangular residues"]}
    data = (DATA / f"phi_j_{level}.txt").read_bytes()
    pins = json.loads((ROOT / "tables.json").read_text())
    assert sha256(data).hexdigest() == pins[str(level)]["sha256"]
    pattern = re.compile(r"\[(\d+),(\d+)\]\s+(-?\d+)")
    result = {}
    for line in data.decode().splitlines():
        match = pattern.fullmatch(line)
        assert match
        i, j, coefficient = map(int, match.groups())
        result[i, j] = coefficient
    return result


def symmetric_value(terms, modulus, trace, norm):
    degree = max(i for i, j in terms)
    sums = [2, trace % modulus]
    for _ in range(2, degree + 1):
        sums.append((trace * sums[-1] - norm * sums[-2]) % modulus)
    return sum(c * pow(norm, j, modulus) * (1 if i == j else sums[i-j])
               for (i, j), c in terms.items()) % modulus


def character(value, p):
    value %= p
    if value == 0:
        return 0
    return 1 if pow(value, (p-1)//2, p) == 1 else -1


class QuadraticField:
    def __init__(self, p):
        self.p = p
        self.a = next(d for d in range(2, p) if character(d, p) == -1)
        self.elements = list(product(range(p), repeat=2))

    def add(self, x, y):
        return ((x[0] + y[0]) % self.p, (x[1] + y[1]) % self.p)

    def scale(self, c, x):
        return (c*x[0] % self.p, c*x[1] % self.p)

    def mul(self, x, y):
        return ((x[0]*y[0] + self.a*x[1]*y[1]) % self.p,
                (x[0]*y[1] + x[1]*y[0]) % self.p)

    def norm(self, x):
        return (x[0]**2 - self.a*x[1]**2) % self.p

    def inv(self, x):
        return self.scale(pow(self.norm(x), -1, self.p), (x[0], -x[1]))

    def diagonal(self, terms, x):
        powers = [(1, 0)]
        for _ in range(max(i+j for i, j in terms)):
            powers.append(self.mul(powers[-1], x))
        accum = (0, 0)
        for (i, j), c in terms.items():
            accum = self.add(accum, self.scale((1+(i != j))*c, powers[i+j]))
        return accum

    def model(self, j):
        k = self.mul(j, self.inv(self.add((1728, 0), self.scale(-1, j))))
        return self.scale(3, k), self.scale(2, k)

    def trace(self, j):
        a, b = self.model(j)
        squares = Counter(self.mul(y, y) for y in self.elements)
        count = 1
        for x in self.elements:
            cube = self.mul(self.mul(x, x), x)
            count += squares[self.add(self.add(cube, self.mul(a, x)), b)]
        return self.p**2 + 1 - count


def prime_field_trace(j, p):
    k = j*pow((1728-j) % p, -1, p) % p
    return -sum(character(x**3 + 3*k*x + 2*k, p) for x in range(p))


def multiply_matrices(m, n, q):
    return tuple(sum(m[2*i+k]*n[2*k+j] for k in range(2)) % q
                 for i in range(2) for j in range(2))


def fixed_seed():
    n, a, u, v = 35, 22, 5, 31
    values = {ell: symmetric_value(load(ell), n, 2*u, u*u-a*v*v) for ell in (5, 35)}
    assert values == {5:20, 35:1}
    field = QuadraticField(5)
    assert field.a == a % 5
    j = (u % 5, v % 5)
    inert_trace = field.trace(j)
    assert inert_trace == -6
    split_j = ((u+v) % 7, (u-v) % 7)
    split_traces = [prime_field_trace(site, 7) for site in split_j]
    assert split_j == (1, 2) and split_traces == [-3, -4]
    q = 7
    companion = (0, -25 % q, 1, inert_trace % q)
    assert character(inert_trace**2-100, q) == -1
    ranks = Counter()
    for matrix in product(range(q), repeat=4):
        if multiply_matrices(matrix, companion, q) == multiply_matrices(companion, matrix, q):
            det = (matrix[0]*matrix[3]-matrix[1]*matrix[2]) % q
            ranks[2 if det else int(any(matrix))] += 1
    assert ranks == {0:1, 2:48}
    return {"input":[n,a,u,v], "public_values":values,
            "gcds":{ell:gcd(value,n) for ell,value in values.items()},
            "inert_trace":inert_trace, "trace_discriminant":inert_trace**2-100,
            "split_j":split_j, "split_traces":split_traces,
            "split_discriminants":[t*t-28 for t in split_traces],
            "torsion_centralizer_ranks":dict(sorted(ranks.items()))}


def native_comparisons(n, p, q, expected):
    field = QuadraticField(p)
    high, low = load(n), load(q)
    zeros = 0
    for j in field.elements:
        scalar = symmetric_value(high, p, 2*j[0], field.norm(j))
        assert scalar == field.norm(field.diagonal(low, j))
        zeros += scalar == 0
    assert zeros == expected
    return {"level":n, "field_size":p*p, "hits":zeros, "misses":p*p-zeros}


if __name__ == "__main__":
    fixtures = ((35,5,7,4), (35,7,5,4), (55,5,11,3), (55,11,5,3))
    print(json.dumps({"fixed_seed":fixed_seed(),
                      "native_comparisons":[native_comparisons(*case) for case in fixtures]},
                     sort_keys=True, indent=2))
