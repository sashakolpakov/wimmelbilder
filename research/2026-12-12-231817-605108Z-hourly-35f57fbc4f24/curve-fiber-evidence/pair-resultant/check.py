"""Exact curve-value and interpolation controls. Standard-library Python 3."""
from itertools import combinations, islice
from json import dumps
from math import gcd, prod


def determinant(matrix):
    if not matrix:
        return 1
    return sum(
        (-1) ** j * entry
        * determinant([row[:j] + row[j + 1:] for row in matrix[1:]])
        for j, entry in enumerate(matrix[0]) if entry
    )


def fiber(x):
    return [1, -2 * x, x * x - x]


def sylvester(x, y):
    first, second = fiber(x), fiber(y)
    matrix = [first + [0], [0] + first, second + [0], [0] + second]
    return determinant(matrix)


def paired(x, y):
    return (x - y) ** 2 * ((y - x - 1) ** 2 - 4 * x)


def compare(n, x, y):
    order = abs(paired(x, y))
    return [order, gcd(pow(2, order, n) - 1, n)] if order else [0, None]


def main():
    pairs = nonzero = ordinary = triples = 0
    for x in range(64):
        for y in range(64):
            assert sylvester(x, y) == paired(x, y)
            pairs += 1
    for modulus in range(2, 49):
        images = {x: set() for x in range(modulus)}
        for y in range(modulus):
            x = y * y % modulus
            images[x].add((x + y) % modulus)
        for x, y in combinations(images, 2):
            if images[x].isdisjoint(images[y]):
                continue
            value = paired(x, y)
            assert value % modulus == 0
            nonzero += int(value != 0)
            ordinary += int(value == 0)
        for b in range(modulus):
            hits = [x for x in range(3 * modulus) if b in images[x % modulus]]
            for triple in islice(combinations(hits, 3), 50):
                vandermonde = prod(y - x for x, y in combinations(triple, 2))
                assert vandermonde and vandermonde % modulus == 0
                triples += 1
    biased = [4 + 22 * i for i in range(10)]
    assert all((x - 4) % 22 == 0 for x in biased)
    assert all(paired(x, y) % 22 == 0 for x, y in combinations(biased, 2))
    example = compare(1219, 4, 64)
    ordinary_control = compare(1219, 4, 9)
    assert example == [12474000, 23] and ordinary_control == [0, None]
    print(dumps(dict(determinants=pairs, genuine_nonzero_pairs=nonzero,
                     ordinary_zero_pairs=ordinary, vandermonde_triples=triples,
                     biased_pairs=45, example=example, ordinary_control=ordinary_control),
                sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
