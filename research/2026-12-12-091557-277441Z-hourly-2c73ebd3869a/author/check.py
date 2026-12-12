"""Exact controls for the finite identities and a fixed interactive test."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd, prod, comb
from sympy import factorint, jacobi_symbol, n_order, legendre_symbol


@cache
def chi(a, p):
    return int(legendre_symbol(a, p))


def joint_controls():
    checked = 0
    for n in (9, 15, 25, 27, 35, 45, 55, 63, 77, 105, 143):
        factors = factorint(n)
        jacobi = [int(jacobi_symbol(i, n)) for i in range(n)]
        reference = sum(jacobi[i] * jacobi[(i+1) % n] for i in range(n))
        for d in range(n):
            actual = sum(jacobi[i]*jacobi[(i+d) % n] for i in range(n))
            mult = prod((1-p) if e % 2 else F(p-1, p-2)
                        for p, e in factors.items() if d % p == 0)
            assert F(actual, reference) == mult
            checked += 1
            for j in range(1, min(min(factors), 8)):
                def H(lag):
                    return sum(all(jacobi[(v+i*lag) % n] != 0
                                   for i in range(j)) for v in range(n))
                ratio = prod(F(p-j, p-1) for p in factors if d % p == 0)
                ratio *= prod(F(p-1, p-j) for p in factors if (d+1) % p == 0)
                assert F(H(d+1), H(d)) == ratio
                checked += 1
    return checked


def field_table(p, k):
    # Work with unnormalized integer likelihoods integrated over the field.
    orders = Counter(int(n_order(u, p)) for u in range(1, p))
    out = Counter()
    collapse_mass = 0
    for d, parents in orders.items():
        count = min(d, k)
        block_sizes = [len(range(i, k, d)) for i in range(count)]
        mass = [[1 if x == 0 else (1 + chi(x, p))**h for x in range(p)]
                for h in block_sizes]
        other = parents * p**(k-count)
        if d == 1:
            subtotal = other * sum(mass[0])
            collapse_mass += subtotal
            out[0] += subtotal
        else:
            other *= prod(sum(row) for row in mass[2:])
            for x, y in product(range(p), repeat=2):
                out[(x-y) % p] += other * mass[0][x] * mass[1][y]
    return out, F(collapse_mass, sum(out.values()))


def sign_word(read):
    first = read((0,))
    offset = 2 if first == 0 else 3
    second = read((1, offset))
    third = read((1, 1, offset, offset))
    fourth = read((0, 1, offset))
    return first, second, third, fourth


def example(n, k):
    native = factorint(n)
    tables = {p: field_table(p, k) for p in native}
    radical = prod(native)
    jtab = [int(jacobi_symbol(i, n)) for i in range(radical)]
    exact = Counter()
    for d in range(radical):
        weight = prod(tables[p][0][d % p] for p in native)
        def read(shifts):
            return prod(jtab[(d+c) % radical] for c in shifts)
        exact[sign_word(read)] += weight
    total = sum(exact.values())
    no = prod(1-tables[p][1] for p in native)
    all_odd = prod(tables[p][1] for p in native if native[p] % 2)
    mixed = 1 - no - all_odd
    ideal = Counter()
    def deterministic(shifts):
        return prod(jtab[c % radical] for c in shifts)
    ideal[sign_word(deterministic)] += all_odd
    for signs in product((-1, 1), repeat=4):
        def fake(shifts):
            return prod(signs[c] for c in shifts)
        ideal[sign_word(fake)] += no/16
        def other(shifts):
            return 0 if 0 in shifts else fake(shifts)
        ideal[sign_word(other)] += mixed/16
    tv = sum(abs(F(exact[w], total)-ideal[w]) for w in set(exact)|set(ideal))/2
    assert sum(ideal.values()) == 1 and 0 < tv < 1
    return float(tv)


def urn():
    total = 0
    for t in range(1, 12):
        for h1 in range(t+1):
            for h2 in range(t-h1+1):
                h3 = t-h1-h2
                marginal = F(1, comb(t+2, 2)*comb(t, h1)*comb(t-h1, h2))
                best = prod(F(h, t)**h for h in (h1,h2,h3))
                assert best <= comb(t+2, 2)*marginal
                total += 1
    return total


if __name__ == "__main__":
    print("exact complete-sum checks", joint_controls())
    print("ordered-string domination checks", urn())
    for n in (13*17, 31*37, 67*71, 107*109, 31**2*37):
        print("interactive example", n, "k=10", f"TV={example(n,10):.8f}")
