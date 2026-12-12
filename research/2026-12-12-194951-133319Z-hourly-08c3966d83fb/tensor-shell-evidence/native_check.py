"""Exhaust the public gate against independent literal field grading; exercise the full call."""

from collections import Counter
from fractions import Fraction
from itertools import product
from random import Random
import json

from native_tensor import NativeParities, encode, parity_basis, sample_tensor


def literal(prime, shifts, rows):
    counts = Counter()
    for x in range(prime):
        local = [pow((x - a) % prime, (prime - 1) // 2, prime) for a in shifts]
        for fill in (1, -1):
            values = [fill if z == 0 else (1 if z == 1 else -1) for z in local]
            word = []
            for row in rows:
                sign = 1
                for j, v in enumerate(values):
                    if row >> j & 1:
                        sign *= v
                word.append(sign)
            counts[tuple(word)] += Fraction(1, 2 * prime)
    return counts


def check():
    shifts = (0, 1, 2, 3)
    primes = [(11, 13), (1009, 1013)]
    cases = tickets = 0
    law_branches = Counter()
    for p, q in primes:
        supplier = NativeParities(p * q, shifts)
        for rows in ((0,), (3,), (3, 5, 6), (1, 2, 4, 8)):
            expected = literal(p, shifts, rows)
            basis, combinations = parity_basis(rows)
            got = Counter()
            for ticket in range(1, supplier.ticket_size + 1):
                mass, kind, _ = supplier.branch(basis, ticket)
                law_branches[kind] += 1
                for z, weight in enumerate(mass):
                    code = encode(z, combinations)
                    signs = tuple(1 - 2 * ((code >> i) & 1) for i in range(len(rows)))
                    got[signs] += Fraction(weight, sum(mass) * supplier.ticket_size)
                tickets += 1
            assert all(got[word] == expected[word] for word in product((-1, 1), repeat=len(rows)))
            cases += 1
    rng = Random(271828)
    probes = [((1, -1, -1, 1), 2), ((-1, 1, -1, 1), (1 << 1024) + 1)]
    draws = []
    for n, repeats in ((11 * 13, 32), (1009 * 1013, 32),
                       (((1 << 31) - 1) * ((1 << 61) - 1), 8)):
        stats = Counter()
        answers = Counter()
        for _ in range(repeats):
            word = sample_tensor(n, shifts, probes, rng, stats)
            assert len(word) == 2 and all(v in (-1, 1) for v in word)
            answers[str(word)] += 1
        draws.append(dict(bits=n.bit_length(), calls=repeats, branch_and_work=dict(stats),
                          outputs=dict(answers)))
    return dict(cases=cases, gate_tickets=tickets, law_branches=dict(law_branches), draws=draws)


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, sort_keys=True))
