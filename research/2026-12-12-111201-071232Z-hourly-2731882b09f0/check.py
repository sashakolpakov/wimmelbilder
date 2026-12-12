"""Exhaustive arithmetic in the frozen common-bit protocol (standard library)."""
import itertools
import json
import math
from fractions import Fraction as F


CASES = {9: [(3, 9)], 15: [(3, 3), (5, 5)], 25: [(5, 25)],
         35: [(5, 5), (7, 7)], 45: [(3, 9), (5, 5)],
         105: [(3, 3), (5, 5), (7, 7)]}


def quadratic_sign(t, p):
    r = pow(t % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def direct_table(p, q):
    table = {}
    count = 0
    for u in range(1, q):
        if u % p == 0:
            continue
        plus = minus = 0
        for a, b in itertools.product(range(q), repeat=2):
            first = 1 + quadratic_sign(u*u + a*u + b, p)
            second = quadratic_sign(u**4 + a*u*u + b, p)
            plus += first * (1 + second)
            minus += first * (1 - second)
            count += 1
        pair = F(plus, q*q), F(minus, q*q)
        collides = u % p == 1
        assert pair == ((2 - F(1, p), F(1, p)) if collides else (1, 1))
        assert table.setdefault(collides, pair) == pair
    return table, count


def normalized(weights):
    total = sum(weights)
    return [F(w, total) for w in weights]


def run():
    prime_powers = sorted(set(itertools.chain.from_iterable(CASES.values())))
    direct = {pq: direct_table(*pq) for pq in prime_powers}
    totals = dict(native_coefficient_parent_triples=sum(v[1] for v in direct.values()),
                  input_tag_count_cases=0, joint_word_pattern_masses=0,
                  corrected_categorical_entries=0, local_character_tables=len(direct))
    for n, factors in CASES.items():
        primes = [p for p, _ in factors]
        radical = math.prod(primes)
        for g in range(1, radical):
            if math.gcd(g, radical) != 1:
                continue
            negatives = {p for p in primes if quadratic_sign(g, p) == -1}
            for h in range(1, 5):
                totals["input_tag_count_cases"] += 1
                def c(p, j):
                    u = 2 - F(1, p)
                    return u**(h-j)*F(1, p)**j if p in negatives else u**h
                def weight(j, subset):
                    return math.comb(h, j)*math.prod(
                        (p-2+c(p,j))/(p-2+c(p,0)) for p in subset
                    )
                pmf = normalized([weight(j, primes) for j in range(h+1)])
                counts = [0]*(h+1)
                for bits in itertools.product(range(2), repeat=h):
                    j = sum(bits)
                    pattern_mass = []
                    conditional = []
                    for pattern in itertools.product(range(2), repeat=len(primes)):
                        product = 1
                        row_average = []
                        for bit in (0, 1):
                            row_average.append(math.prod(
                                direct[pq][0][bool(flag)][int(bit and pq[0] in negatives)]
                                for pq, flag in zip(factors, pattern)))
                        for b in bits:
                            product *= row_average[b]
                        prior = math.prod(F(1 if flag else p-2, p-1)
                                          for p, flag in zip(primes, pattern))
                        pattern_mass.append(prior*product)
                        conditional.append(math.prod(
                            (c(p,j) if flag else p-2)/(p-2+c(p,j))
                            for p, flag in zip(primes, pattern)))
                        aligned_minus = {p for p, f in zip(primes, pattern) if f and p in negatives}
                        aligned_plus = {p for p, f in zip(primes, pattern) if f and p not in negatives}
                        def rate(subset):
                            return (math.prod(2-F(1,p) for p in subset)
                                    +math.prod(F(1,p) for p in subset))/2 if subset else F(1)
                        ideal = math.prod(2-F(1,p) for p in aligned_plus)*rate(aligned_minus)
                        assert sum(row_average)/2 == ideal
                        # Integrating each common bit preserves independence across rows.
                        bit_one = row_average[1]/sum(row_average)
                        assert ideal**h*2**h*bit_one**j*(1-bit_one)**(h-j) == product
                        if len(negatives) >= 2 and aligned_minus != negatives:
                            assert rate(aligned_minus)/rate(negatives) <= F(18,25)
                        totals["joint_word_pattern_masses"] += 1
                    assert normalized(pattern_mass) == conditional
                    counts[j] += sum(pattern_mass)
                assert normalized(counts) == pmf
                if n != 105:
                    continue
                delta = F(1,n)
                eps = delta*min(pmf)/8
                partial = [normalized([weight(j,set(primes)-{p}) for j in range(h+1)])
                           for p in primes]
                for i, true_mass in enumerate(pmf):
                    q = (1-eps)*true_mass + eps*sum(row[i] for row in partial)/len(primes)
                    c0 = (1-delta)/(delta*true_mass)
                    pos, neg = [eps*sum(max(0,s*(true_mass-row[i])) for row in partial)/len(primes)
                                for s in (1,-1)]
                    accept = (1+c0*pos-c0*neg)/2
                    assert max(c0*pos,c0*neg) <= F(1,8)
                    assert 0 <= accept <= 1
                    assert (1-delta)*q + delta*2*true_mass*accept == true_mass
                    totals["corrected_categorical_entries"] += 1
    return totals


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
