from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, prod
import json

primes = [3, 5, 7, 11, 13]
large = 2**127 - 1
exponents = [1, 2, 3, 4, 6, 12, 18, 36, 120, large]

def ladder_signature(x, e, p):
    odd = e
    while odd % 2 == 0:
        odd //= 2
    value = pow(x, odd, p)
    mask = []
    while odd <= e:
        mask.append(value == 1)
        value = value * value % p
        odd *= 2
    return tuple(mask)

def partitions(k):
    result = [()]
    for _ in range(k):
        result = [part + (label,) for part in result for label in range(max(part, default=-1) + 2)]
    return result

def test_ladders():
    count = 0
    minimum = None
    for p, q in combinations(primes, 2):
        for e in exponents:
            both = 0
            separate = 0
            for u, v in product(range(1, p), range(1, q)):
                su, sv = ladder_signature(u, e, p), ladder_signature(v, e, q)
                both += su[-1] and sv[-1]
                separate += su != sv
                count += 1
            size = (p - 1) * (q - 1)
            a, b = Fraction(gcd(e, p-1), p-1), Fraction(gcd(e, q-1), q-1)
            assert Fraction(both, size) == a*b
            ratio = Fraction(separate, size) / max(a, b)
            assert ratio >= Fraction(1, 2)
            minimum = ratio if minimum is None else min(minimum, ratio)
    return {'pairs_of_primes_and_exponents': 100, 'unit_pairs': count, 'minimum_separation_over_larger_inclusion': str(minimum)}

def test_fibers():
    cases = 0
    for p, e in product(primes, exponents):
        m = (p-1) // gcd(e, p-1)
        kernel_draws = Counter(pow(z, m, p) for z in range(1, p))
        for rep in range(1, p):
            predicted = Counter({z*rep % p: times for z, times in kernel_draws.items()})
            actual = {u for u in range(1, p) if pow(u, e, p) == pow(rep, e, p)}
            assert set(predicted) == actual and len(set(predicted.values())) == 1
            cases += 1
    return cases

def test_posteriors():
    coefficients_times_parents = 0
    comparisons = 0
    cases = []
    for p, k, e in product([3, 5, 7], [2, 3], [1, 2, 3, 6, large]):
        chi = [0] + [1 if pow(z, (p-1)//2, p) == 1 else -1 for z in range(1, p)]
        images = Counter(tuple(pow(u, e, p) for u in units) for units in product(range(1, p), repeat=k))
        totals = defaultdict(Counter)
        for coeff in product(range(p), repeat=k):
            evaluation = [chi[(t**k + sum(c*t**j for j, c in enumerate(coeff))) % p] for t in range(p)]
            for points, count in images.items():
                occupied = len(set(points))
                signs = tuple(evaluation[t] for t in points)
                totals[occupied][signs] += count
                coefficients_times_parents += count
        m = (p-1) // gcd(e, p-1)
        table = partitions(k)
        for read in product([-1, 1], repeat=k):
            predicted = Counter()
            for blocks in table:
                b = max(blocks)+1
                if b > m:
                    continue
                multiplicity = gcd(e, p-1)**k * prod(m-j for j in range(b))
                weight = p**(k-b)
                for j in range(b):
                    signs = [read[i] for i in range(k) if blocks[i] == j]
                    weight *= 1 + ((p-1) * 2**(len(signs)-1) if len(set(signs)) == 1 else 0)
                predicted[b] += multiplicity * weight
            for b in range(1, k+1):
                actual = sum(count * prod(1+x*y for x,y in zip(signs, read))
                             for signs, count in totals[b].items())
                assert actual == predicted[b], (p, k, e, read, actual, predicted[b])
                comparisons += 1
        cases.append((p,k,e))
    return {'cases': len(cases), 'coefficient_parent_pairs': coefficients_times_parents, 'occupancy_likelihood_comparisons': comparisons}

if __name__ == '__main__':
    result = {'ladder': test_ladders(), 'fiber_cases': test_fibers(), 'posterior': test_posteriors()}
    print(json.dumps(result, sort_keys=True, indent=2))
