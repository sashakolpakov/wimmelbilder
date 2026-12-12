"""Exact reference sampler for repeated equal-target monic quadratics at h=ceil(log2(2n)).

sample(n) returns the jointly distributed coefficients, noncoincident field primes and
saturated agreement masks. To return the parent and both addresses, also supply the
actual radical (its factorization is unnecessary), or set squarefree=True on a promised
squarefree input. Small algebraic checks do not certify either promise.

Uses independent Poisson proposals with exact rational thinning, without enumerating
large bands or factoring the input or random gcds. The implementation is for the
canonical count only. It does not implement the lower-count LPP smoothness algorithm.
The default primality predicate is the proven python-flint fmpz.is_prime interface.
A proven polynomial-time predicate can be injected for the formal bit-complexity model.

Example: python canonical_quadratic_sampler.py 45 --radical 15 --seed 20261212
"""
import argparse
from dataclasses import asdict, dataclass
from fractions import Fraction
from math import factorial, gcd
import json
import random


@dataclass(frozen=True)
class Sample:
    n: int
    noncoincident_primes: tuple[int, ...]
    coefficients: tuple[tuple[int, int], ...]  # Each pair (A,B) means X^2+A*X+B.
    agreement_masks: tuple[int, ...]  # Products of full prime powers, one per row.
    parent: int | None

    @property
    def first_collision(self):
        return self.agreement_masks[0] == self.n

    @property
    def addresses(self):
        if self.parent is None:
            return None
        return self.parent, self.parent * self.parent % self.n


def _flint_prime_test(value):
    from flint import fmpz
    return bool(fmpz(value).is_prime())


def _coin(probability, rng):
    if not probability:
        return False
    if probability == 1:
        return True
    return rng.randrange(probability.denominator) < probability.numerator


def _geometric(rng):
    """Number of tails before a fair head, supported on 0,1,... ."""
    count = 0
    while rng.randrange(2):
        count += 1
    return count


def _poisson_one(rng):
    while True:
        j = _geometric(rng)
        if _coin(Fraction(1 << j, 2 * factorial(j)), rng):
            return j


def _thinned_addresses(limit, probability_at, rng):
    """Independent marks of probability d at positive addresses <=limit.

    Each length-S band has Poisson(2) independent uniform address proposals.
    Conditional on an occurrence, its mean acceptance is -S*log(1-d)/2:
    average S*d*(2*d)^j/(j+1) over j from _geometric. Poisson splitting and
    thinning make the nonempty probabilities d, independently. Arithmetic
    uses only rationals. Requires 2*d<=1 and S*d<=1.
    """
    marked = set()
    size = 1
    while size <= limit:
        occurrences = _poisson_one(rng) + _poisson_one(rng)
        for _ in range(occurrences):
            address = size + rng.randrange(size)
            if address > limit:
                continue
            d = probability_at(address)
            if not d:
                continue
            if 2 * d > 1 or size * d > 1:
                raise ArithmeticError("address probability exceeds the thinning envelope")
            j = _geometric(rng)
            if _coin(size * d * (2 * d) ** j / (j + 1), rng):
                marked.add(address)
        size *= 2
    return marked


def _noncoincident_probability(p, h):
    distinct = (p - 2) * p**h
    return Fraction(distinct, distinct + (2 * p - 1) ** h)


def _noncoincident_primes(n, h, rng, prime_test):
    cutoff = max(5, h)
    primes = set()
    for p in range(3, min(cutoff, n) + 1, 2):
        if n % p == 0 and prime_test(p) and _coin(_noncoincident_probability(p, h), rng):
            primes.add(p)

    def at_complement(s):
        p, remainder = divmod(n, s)
        if remainder or p <= cutoff or not prime_test(p):
            return Fraction(0)
        return _noncoincident_probability(p, h)

    # The complement address s=n/p always uses the original n.
    complements = _thinned_addresses(n // (cutoff + 1), at_complement, rng)
    primes.update(n // s for s in complements)
    return tuple(sorted(primes))


def _full_power(n, p):
    power = p
    while n % (power * p) == 0:
        power *= p
    return power


def _unit(n, rng):
    while True:
        x = rng.randrange(n)
        if gcd(x, n) == 1:
            return x


def _crt(components):
    value, modulus = 0, 1
    for residue, size in components:
        if size != 1:
            step = (residue - value) * pow(modulus, -1, size) % size
            value += modulus * step
            modulus *= size
    return value


def _coincident_coefficients(m, rng, prime_test):
    if m == 1:
        return 0, 0

    def zero_probability(p):
        if m % p or not prime_test(p):
            return Fraction(0)
        return Fraction(1, 2 * p - 1)

    # A new independent collection of CRT zero flags for every polynomial.
    zeros = _thinned_addresses(m, zero_probability, rng)
    remaining = m
    values = []
    for p in sorted(zeros):
        power = _full_power(m, p)
        remaining //= power
        values.append((p * rng.randrange(power // p), power))
    if remaining != 1:
        values.append((pow(_unit(remaining, rng), 2, remaining), remaining))
    at_one = _crt(values)
    a = rng.randrange(m)
    return a, (at_one - 1 - a) % m


def _distinct_coefficients(p, power, u, rng):
    v = u * u % p
    # Squaring a uniform FIELD element gives the posterior singleton law,
    # including exactly 1/p at zero.
    y = pow(rng.randrange(p), 2, p)
    z = pow(rng.randrange(p), 2, p)
    a = ((z - v*v) - (y - u*u)) * pow(v-u, -1, p) % p
    b = (y - u*u - a*u) % p
    return a + p*rng.randrange(power//p), b + p*rng.randrange(power//p), y == z


def sample(n, *, radical=None, squarefree=False, rng=None, prime_test=None):
    """Sample one complete coefficient bank at the canonical count.

    A supplied radical must equal rad(n); squarefree=True is an input promise.
    Without either, the parent is omitted and the coefficient/mask law is exact
    at all odd n>1. rng must implement uniform randrange; defaults to SystemRandom.
    The prime_test callback, if supplied, must be a proven primality predicate.
    """
    if not isinstance(n, int) or n < 3 or n % 2 == 0:
        raise ValueError("n must be an odd integer greater than one")
    if squarefree:
        if radical is not None and radical != n:
            raise ValueError("a squarefree input has radical n")
        radical = n
    h = (2*n-1).bit_length()
    if radical is not None:
        if (not isinstance(radical, int) or radical < 2 or n % radical
                or pow(radical, h, n) != 0):
            raise ValueError("the supplied radical is incompatible with n")
    rng = random.SystemRandom() if rng is None else rng
    prime_test = _flint_prime_test if prime_test is None else prime_test
    named = _noncoincident_primes(n, h, rng, prime_test)
    pieces = []
    remaining = n
    for p in named:
        power = _full_power(n, p)
        remaining //= power
        pieces.append((p, power, rng.randrange(2, p)))

    rows, masks = [], []
    for _ in range(h):
        a0, b0 = _coincident_coefficients(remaining, rng, prime_test)
        a_components, b_components = [(a0, remaining)], [(b0, remaining)]
        mask = n
        for p, power, u in pieces:
            a, b, match = _distinct_coefficients(p, power, u, rng)
            a_components.append((a, power))
            b_components.append((b, power))
            if not match:
                mask //= power
        rows.append((_crt(a_components), _crt(b_components)))
        masks.append(mask)

    parent = None
    if radical is not None:
        lifts = []
        rad_remaining = radical
        for p, power, u in pieces:
            rad_remaining //= p
            lifts.append((u + p*rng.randrange(power//p), power))
        if remaining % rad_remaining:
            raise ValueError("the supplied radical has an incompatible exponent")
        if remaining != 1:
            lifts.append((1 + rad_remaining*rng.randrange(remaining//rad_remaining), remaining))
        parent = _crt(lifts)
    return Sample(n, named, tuple(rows), tuple(masks), parent)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("n", type=int)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--radical", type=int, help="supply the true radical without its factors")
    group.add_argument("--squarefree", action="store_true", help="promise that n is squarefree")
    parser.add_argument("--seed", type=int, help="use a reproducible pseudorandom test stream")
    args = parser.parse_args()
    rng = random.Random(args.seed) if args.seed is not None else None
    draw = sample(args.n, radical=args.radical, squarefree=args.squarefree, rng=rng)
    output = asdict(draw)
    output.update(count=len(draw.coefficients), addresses=draw.addresses,
                  first_collision=draw.first_collision)
    print(json.dumps(output, sort_keys=True))


if __name__ == "__main__":
    main()
