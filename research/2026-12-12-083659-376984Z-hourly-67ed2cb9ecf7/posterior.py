"""Exact local posterior for a monic degree-k polynomial with k free coefficients.

The caller supplies a known odd prime p and a sign word.  No factorization
oracle, floating-point probability, or enumeration of p^k addresses is used.
"""
from fractions import Fraction
from functools import lru_cache
from math import comb, lcm
from random import SystemRandom


def falling(p, m):
    if m > p:
        return 0
    out = 1
    for j in range(m):
        out *= p - j
    return out


def block_weight(p, plus, minus):
    size = plus + minus
    if not size:
        raise ValueError('a block must be nonempty')
    if plus and minus:
        return Fraction(1, p)
    return Fraction(1 + (p - 1) * 2 ** (size - 1), p)


def choice_exact(items, weights, rng):
    pairs = [(x, Fraction(w)) for x, w in zip(items, weights) if w]
    if not pairs or any(w < 0 for _, w in pairs):
        raise ValueError('nonnegative weights with positive total required')
    den = 1
    for _, w in pairs:
        den = lcm(den, w.denominator)
    integers = [w.numerator * (den // w.denominator) for _, w in pairs]
    draw = rng.randrange(sum(integers))
    for (item, _), weight in zip(pairs, integers):
        if draw < weight:
            return item
        draw -= weight
    raise AssertionError('unreachable')


class LocalPosterior:
    def __init__(self, p, signs):
        self.p = int(p)
        self.signs = tuple(signs)
        if self.p < 3 or self.p % 2 == 0 or any(s not in (-1, 1) for s in self.signs):
            raise ValueError('known odd prime and signs +/-1 required')
        self.k = len(self.signs)
        self.i = self.signs.count(1)
        self.j = self.k - self.i

    @lru_cache(None)
    def partitions(self, i, j, m):
        if min(i, j, m) < 0 or m > i + j:
            return Fraction(0)
        if i + j == 0:
            return Fraction(m == 0)
        if m == 0:
            return Fraction(0)
        answer = Fraction(0)
        if i:
            for a in range(1, i + 1):
                for b in range(j + 1):
                    answer += (comb(i - 1, a - 1) * comb(j, b)
                               * block_weight(self.p, a, b)
                               * self.partitions(i - a, j - b, m - 1))
        else:
            for b in range(1, j + 1):
                answer += (comb(j - 1, b - 1) * block_weight(self.p, 0, b)
                           * self.partitions(0, j - b, m - 1))
        return answer

    def masses(self):
        return tuple(Fraction(falling(self.p, m), self.p ** self.k)
                     * self.partitions(self.i, self.j, m)
                     for m in range(self.k + 1))

    def normalizer(self):
        return sum(self.masses(), Fraction(0))

    def collision_probability(self):
        weights = self.masses()
        return sum(weights[:-1], Fraction(0)) / sum(weights, Fraction(0))

    def _partition(self, plus, minus, m, rng):
        if not plus and not minus:
            return []
        i, j = len(plus), len(minus)
        options, weights = [], []
        for a in range(1 if i else 0, i + 1):
            for b in range(0 if i else 1, j + 1):
                ways = comb(i - 1, a - 1) * comb(j, b) if i else comb(j - 1, b - 1)
                options.append((a, b))
                weights.append(ways * block_weight(self.p, a, b)
                               * self.partitions(i - a, j - b, m - 1))
        a, b = choice_exact(options, weights, rng)
        if i:
            block = [plus[0]] + rng.sample(plus[1:], a - 1) + rng.sample(minus, b)
        else:
            block = [minus[0]] + rng.sample(minus[1:], b - 1)
        chosen = set(block)
        return [block] + self._partition([x for x in plus if x not in chosen],
                                         [x for x in minus if x not in chosen], m - 1, rng)

    def sample(self, rng=None, collision=None):
        """Return (addresses, free coefficients), optionally conditional on collision.

        Coefficients are in increasing degree order; the degree-k coefficient is1.
        rng defaults to SystemRandom. Seeded random.Random is allowed for replay.
        """
        rng = SystemRandom() if rng is None else rng
        masses = self.masses()
        permitted = [m for m in range(self.k + 1)
                     if collision is None or (m < self.k) == collision]
        m = choice_exact(permitted, [masses[x] for x in permitted], rng)
        blocks = self._partition([i for i, s in enumerate(self.signs) if s == 1],
                                 [i for i, s in enumerate(self.signs) if s == -1], m, rng)
        sites = []
        while len(sites) < m:
            x = rng.randrange(self.p)
            if x not in sites:
                sites.append(x)
        values = []
        for block in blocks:
            a = sum(self.signs[i] == 1 for i in block)
            b = len(block) - a
            if a and b:
                values.append(0)
                continue
            zero_den = 1 + (self.p - 1) * 2 ** (len(block) - 1)
            if rng.randrange(zero_den) == 0:
                values.append(0)
                continue
            desired = 1 if a else self.p - 1
            while True:
                z = rng.randrange(1, self.p)
                if pow(z, (self.p - 1) // 2, self.p) == desired:
                    values.append(z)
                    break
        coefficients = [0] * self.k
        for j in range(m, self.k):
            coefficients[j] = rng.randrange(self.p)
        targets = [(v - pow(x, self.k, self.p)
                    - sum(coefficients[j] * pow(x, j, self.p) for j in range(m, self.k))) % self.p
                   for x, v in zip(sites, values)]
        coefficients[:m] = interpolate(sites, targets, self.p)
        addresses = [None] * self.k
        for site, block in zip(sites, blocks):
            for i in block:
                addresses[i] = site
        return tuple(addresses), tuple(coefficients)


def interpolate(sites, values, p):
    """Coefficients of the degree <len(sites) interpolant over a known prime."""
    n = len(sites)
    out = [0] * n
    for i, (x, value) in enumerate(zip(sites, values)):
        basis = [1]
        den = 1
        for j, y in enumerate(sites):
            if j == i:
                continue
            nxt = [0] * (len(basis) + 1)
            for k, c in enumerate(basis):
                nxt[k] = (nxt[k] - y * c) % p
                nxt[k + 1] = (nxt[k + 1] + c) % p
            basis = nxt
            den = den * (x - y) % p
        scalar = value * pow(den, -1, p) % p
        for j, c in enumerate(basis):
            out[j] = (out[j] + scalar * c) % p
    return out
