from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt, prod
import json


PRIMES = (19, 13, 11)
BASE_EXP = 2
BASE = 3 ** BASE_EXP
M = BASE ** len(PRIMES) * prod(PRIMES)
FIXTURES = ((25, ((5, 2),)), (35, ((5, 1), (7, 1))),
            (49, ((7, 2),)), (125, ((5, 3),)),
            (175, ((5, 2), (7, 1))), (391, ((17, 1), (23, 1))),
            (1225, ((5, 2), (7, 2))))


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def subset_product(mask):
    return prod(p for i, p in enumerate(PRIMES)
                if mask & (1 << (len(PRIMES) - 1 - i)))


def native_divisors(factors):
    out = [1]
    for p, e in factors:
        out = [d * p ** a for d in out for a in range(e + 1)]
    return sorted(out)


class RankedPad:
    def __init__(self, S):
        self.S = S
        self.E = S + BASE_EXP * len(PRIMES)
        self.value = 3 ** self.E * prod(PRIMES)
        self.calls = 0

    def weight_allowed(self, layer, weight):
        return 0 <= layer - BASE_EXP * weight <= self.E

    def prefix_count(self, last, layer):
        if last < 0:
            return 0
        answer = used = 0
        k = len(PRIMES)
        for i in range(k):
            places = k - i - 1
            if last & (1 << places):
                answer += sum(comb(places, z) for z in range(places + 1)
                              if self.weight_allowed(layer, used + z))
                used += 1
        return answer + self.weight_allowed(layer, used)

    def rank(self, X):
        self.calls += 1
        if X < 1:
            return 0
        if X >= self.value:
            return (self.E + 1) * 2 ** len(PRIMES)
        b = 0
        while 3 ** (b + 1) <= X:
            b += 1
        answer = sum(comb(len(PRIMES), z) *
                     max(0, min(self.E + 1, b - 1 - BASE_EXP * z))
                     for z in range(len(PRIMES) + 1))
        for layer in (b - 1, b):
            if layer < 0:
                continue
            low, high = -1, 2 ** len(PRIMES)
            while high - low > 1:
                mid = (low + high) // 2
                fits = (3 ** layer * subset_product(mid)
                        <= X * BASE ** mid.bit_count())
                if fits:
                    low = mid
                else:
                    high = mid
            answer += self.prefix_count(low, layer)
        return answer

    def interval_with_pair(self, lo, hi, R1, R2):
        return sum(self.rank(hi // r) - self.rank((lo - 1) // r)
                   for r in (1, R1, R2, R1 * R2))


def exponent_S(n):
    z = 0
    while 3 ** z < 2 * n:
        z += 1
    S = z + 2
    return S if S % 2 else S + 1


def trivial_count(n, w, j, pad, R1, R2):
    if j * j < w:
        return 0
    k = isqrt(j * j - w)
    return pad.interval_with_pair(j - k, j + k, R1, R2)


def nearest(x):
    return (2 * x.numerator + x.denominator) // (2 * x.denominator)


def receiver(n, pad, R1, R2, energy_oracle):
    w = n * pad.value * R1 * R2
    J = isqrt(17 * w // 16)
    reads = 0
    start_ranks = pad.calls

    def useful(j):
        nonlocal reads
        assert w <= j * j and 16 * j * j <= 17 * w
        reads += 1
        observed = energy_oracle(j) + (1 if reads % 2 else -1)
        total = nearest(Fraction(1 + 4 * j - observed, 8))
        result = total - trivial_count(n, w, j, pad, R1, R2)
        assert result >= 0
        return result

    assert useful(J) > 0
    lo, hi = isqrt(w), J
    assert lo * lo < w
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if useful(mid):
            hi = mid
        else:
            lo = mid
    d2 = hi * hi - w
    d = isqrt(d2)
    assert d * d == d2
    x, y = hi - d, hi + d
    assert x * y == w
    f = gcd(x, n)
    assert 1 < f < n and n % f == 0
    assert pad.calls - start_ranks == 8 * reads
    return {'first_index': hi, 'factor': f, 'readings': reads,
            'cutoff_rank_calls': pad.calls - start_ranks}


assert all(is_prime(p) for p in PRIMES)
assert prod(PRIMES) < 4 * BASE ** len(PRIMES)
for i, p in enumerate(PRIMES):
    tail = PRIMES[i + 1:]
    assert p * BASE ** len(tail) > BASE * prod(tail)
ratios = [Fraction(subset_product(mask), BASE ** mask.bit_count())
          for mask in range(2 ** len(PRIMES))]
assert ratios == sorted(ratios)
pool = [p for p in range(128, 257) if is_prime(p)]
pairs = list(combinations(pool, 2))
counts = Counter()
controls = []
support_for_35 = None

for n, factors in FIXTURES:
    assert prod(p ** e for p, e in factors) == n
    assert all(is_prime(p) for p, _ in factors)
    S = exponent_S(n)
    pad = RankedPad(S)
    reference_pad = sorted(3 ** a * subset_product(mask)
                           for a in range(pad.E + 1)
                           for mask in range(2 ** len(PRIMES)))
    assert len(set(reference_pad)) == len(reference_pad)
    assert reference_pad[-1] == pad.value
    for x in sorted({0, pad.value + 1} |
                    {x for d in reference_pad for x in (d - 1, d)}):
        assert pad.rank(x) == bisect_right(reference_pad, x)
        counts['base_rank_cutoffs'] += 1
    assert all(gcd(p, n * pad.value) == 1 for p in pool)
    support = [n * pad.value * R1 * R2 for R1, R2 in pairs]
    assert len(set(support)) == len(pairs)
    ordered = Counter(n * pad.value * r * s for r in pool for s in pool if r != s)
    assert set(ordered.values()) == {2} and set(ordered) == set(support)
    counts['unordered_product_injectivity_cases'] += len(pairs)
    counts['ordered_draw_cases'] += sum(ordered.values())
    p = factors[0][0]
    q = n // p
    for (R1, R2), w in zip(pairs, support):
        found = False
        for s in range(-S, S + 1, 2):
            for mask in range(2 ** len(PRIMES)):
                counts['coverage_masks_tested'] += 1
                D = BASE ** (len(PRIMES) - mask.bit_count()) * subset_product(mask)
                E = M // D
                x = p * R1 * 3 ** ((S + s) // 2) * D
                y = q * R2 * 3 ** ((S - s) // 2) * E
                assert x * y == w and gcd(x, n) == p
                if 4 * (x + y) ** 2 <= 17 * w:
                    found = True
                    break
            if found:
                break
        assert found, (n, R1, R2)
        counts['near_window_coverage_cases'] += 1

    for pair_index in (0, len(pairs) // 2, len(pairs) - 1):
        R1, R2 = pairs[pair_index]
        w = n * pad.value * R1 * R2
        J = isqrt(17 * w // 16)
        all_aux = sorted(d * r for d in reference_pad
                         for r in (1, R1, R2, R1 * R2))
        all_native = native_divisors(factors)
        full = sorted(d * a for d in all_native for a in all_aux)
        assert len(full) == len(set(full)) and full[-1] == w
        records = []
        for x in full:
            if x * x >= w:
                break
            y = w // x
            jump = (x + y) // 2
            useful = 1 < gcd(x, n) < n or 1 < gcd(y, n) < n
            records.append((jump, x, y, useful))
        records.sort()
        jumps = [r[0] for r in records]
        useful_jumps = [r[0] for r in records if r[3]]
        cutoffs = {isqrt(w), J}
        for jump, x, y, flag in records:
            if jump <= J:
                cutoffs.update((jump - 1, jump))
                counts['near_window_pair_jumps'] += 1
                if not flag:
                    coprime = x if gcd(x, n) == 1 else y
                    assert gcd(coprime, n) == 1
                    counts['trivial_coprime_below_sqrt' if coprime * coprime < w
                           else 'trivial_coprime_above_sqrt'] += 1
        for j in sorted(cutoffs):
            total = bisect_right(jumps, j)
            correction = trivial_count(n, w, j, pad, R1, R2)
            expected_trivial = sum(jump <= j and not flag
                                   for jump, _, _, flag in records)
            assert correction == expected_trivial
            assert total - correction == bisect_right(useful_jumps, j)
            counts['two_sided_rank_corrections'] += 1
        energy = lambda j: 1 + 4 * j - 8 * bisect_right(jumps, j)
        result = receiver(n, pad, R1, R2, energy)
        assert result['first_index'] == useful_jumps[0]
        controls.append({'n': n, 'S': S, 'R1': R1, 'R2': R2,
                         'modulus': w, **result})
    if n == 35:
        support_for_35 = sorted(support)

assert counts['trivial_coprime_below_sqrt'] > 0
assert counts['trivial_coprime_above_sqrt'] > 0
selected = support_for_35[::7]
exceptions = set(selected) | {w + 1 for w in selected}
bands = sorted({w.bit_length() - 1 for w in support_for_35})
band_rows = []
for b in bands:
    samples = [w for w in support_for_35 if w.bit_length() - 1 == b]
    bad = [w for w in samples if w in exceptions]
    all_bad = [w for w in exceptions if w.bit_length() - 1 == b]
    assert len(bad) <= len(all_bad)
    band_rows.append({'binary_exponent': b, 'sampled_moduli': len(samples),
                      'sampled_exceptions': len(bad), 'all_exceptions': len(all_bad)})
bad_probability = Fraction(len(selected), len(support_for_35))
exception_bound = Fraction(sum(r['all_exceptions'] for r in band_rows),
                           len(support_for_35))
assert bad_probability <= exception_bound
counts['receiver_moduli'] = len(controls)
report = {'status': 'PASS', 'pad': {'base': BASE, 'primes': PRIMES, 'M': M},
          'auxiliary_prime_pool': pool, 'pairs_per_native_fixture': len(pairs),
          'counts': dict(sorted(counts.items())), 'receiver_controls': controls,
          'exception_support_control': {
              'native_n': 35, 'bands': band_rows,
              'maximum_atom': str(Fraction(1, len(pairs))),
              'actual_bad_probability': str(bad_probability),
              'dyadic_exception_numerator_bound': str(exception_bound)}}
print(json.dumps(report, indent=2, sort_keys=True))
