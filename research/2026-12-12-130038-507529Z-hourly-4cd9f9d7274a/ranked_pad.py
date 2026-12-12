"""Construct a structured pad and count all its divisors through an integer cutoff."""
from bisect import bisect_right
from math import comb, isqrt, prod
from secrets import SystemRandom

from flint import fmpz


def cube_root(n):
    lo, hi = 0, 1 << ((n.bit_length() + 2) // 3)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid**3 <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


def make_primes(k, rng=None):
    """Sample certified primes in the paper's windows. Return primes and candidate counts."""
    rng = SystemRandom() if rng is None else rng
    base = 3 ** (8*k + 10)
    x = 4 * base
    primes, trials = [], []
    for _ in range(k):
        x = isqrt(x * base)
        length = cube_root(x*x)
        count = 0
        while True:
            candidate = rng.randrange(x - length + 1, x + 1)
            count += 1
            if fmpz(candidate).is_prime():
                primes.append(candidate)
                trials.append(count)
                break
    return primes, trials


class DivisorRank:
    """Rank exact thresholds on 3^E times a product of the issued distinct primes."""

    def __init__(self, primes, s):
        self.primes = tuple(primes)
        self.k = len(primes)
        self.m = 8*self.k + 10
        self.base = 3**self.m
        self.exponent = self.m*self.k + s
        assert all(p > self.base for p in primes)
        assert self.primes == tuple(sorted(set(primes), reverse=True))
        assert all(fmpz(p).is_prime() for p in primes)
        assert prod(primes) < 4 * self.base**self.k
        tail, denom = 1, 1
        for p in reversed(primes):
            assert p * denom > tail * self.base
            tail *= p
            denom *= self.base
        self.max_layer = self.exponent + self.m*self.k
        self.value = 3**self.exponent * prod(primes)
        self.total = (self.exponent+1) * 2**self.k

    def layer_rank(self, layer, x, scale):
        # Greedily find the lexicographically last allowed-by-size mask.
        # The weight restriction gets applied to entire prefix blocks.
        numer, denom, used = scale, 1, 0
        count = 0
        for i, p in enumerate(self.primes):
            if numer*p > x*denom*self.base:
                continue
            remaining = self.k-i-1
            count += sum(comb(remaining, added) for added in range(remaining+1)
                         if 0 <= layer-self.m*(used+added) <= self.exponent)
            used += 1
            numer *= p
            denom *= self.base
        return count + int(0 <= layer-self.m*used <= self.exponent)

    def rank(self, x):
        if x < 1:
            return 0
        if x >= self.value:
            return self.total
        lo, hi = 0, self.max_layer+2
        while lo < hi:
            mid = (lo+hi+1)//2
            if 3**mid <= x:
                lo = mid
            else:
                hi = mid-1
        b = lo
        full = sum(comb(self.k,z)*max(0,min(self.exponent+1,b-1-self.m*z))
                   for z in range(self.k+1))
        return full + sum(self.layer_rank(layer, x, 3**layer)
                          for layer in (b-1,b) if layer >= 0)

    def pairs(self, j):
        disc = j*j-self.value
        if j < 0 or disc < 0:
            return 0
        return self.rank(isqrt(self.value))-self.rank(j-isqrt(disc)-1)
