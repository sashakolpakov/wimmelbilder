"""Exact Fejer reports for the likelihood-averaged tagged quadratic law.

sample(n, g, h, D) takes NO factors. Promises: n is a product of two
distinct odd primes, Jacobi(g,n)=-1, and 1<=D<=q for the negative prime q.
It returns S_i=f_i(U) and Z_i=f_i(1)+E_i mod n, not the hidden target bits,
parent, coefficients, or a hard-bin report. All rows share the true parent.

The noise coin uses certified rational sine enclosures by default. The
optional backend='flint' uses Arb ball arithmetic, only if a noise coin
is actually needed. No primality or factorization library is required.
Default entropy is SystemRandom. A supplied seeded RNG is a replay tool.
Expected bit work is polynomial in h and log n under the stated promises;
ticket-triggered trial division has no comparable worst-case bound.
"""

import argparse
from dataclasses import dataclass, asdict
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt, lcm
import json
import random


@dataclass(frozen=True)
class Sample:
    values: tuple[int, ...]
    reports: tuple[int, ...]


def jacobi(a, n):
    if n <= 0 or n % 2 == 0:
        raise ValueError("Jacobi denominator must be positive and odd")
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def coin(probability, rng):
    probability = F(probability)
    if not 0 <= probability <= 1:
        raise ValueError("probability outside [0,1]")
    if probability == 0:
        return False
    if probability == 1:
        return True
    return rng.randrange(probability.denominator) < probability.numerator


def unit(n, rng):
    if n == 1:
        return 0
    while True:
        x = rng.randrange(n)
        if gcd(x, n) == 1:
            return x


class _Context:
    """Factors are learned only from ticket gcds; no factor input exists."""
    def __init__(self, n, g, h, rng, stats):
        self.n, self.g, self.h, self.rng = n, g, h, rng
        self.factors = None
        self.plus_type = None
        self.stats = stats

    def count(self, key):
        if self.stats is not None:
            self.stats[key] = self.stats.get(key, 0) + 1

    def ticket(self):
        self.count("gcd_tickets")
        d = gcd(self.rng.randrange(self.n), self.n)
        if d == 1:
            return ()
        if self.factors is None:
            if d < self.n:
                self.factors = (d, self.n // d)
                self.count("proper_gcds")
            else:
                self.count("zero_ticket_trial_branches")
                p = 3
                while p <= isqrt(self.n) and self.n % p:
                    p += 2
                if p > isqrt(self.n):
                    raise ValueError("input violates the semiprime promise")
                self.factors = (p, self.n // p)
        return tuple(p for p in self.factors if d % p == 0)

    def oriented_factors(self):
        if self.factors is None:
            raise ArithmeticError("factors have not been exposed by a ticket")
        a, b = self.factors
        if jacobi(self.g, a) == 1:
            return a, b
        return b, a


def _values(ctx):
    rows = []
    for _ in range(ctx.h):
        zero_modulus = 1
        for p in ctx.ticket():
            if jacobi(ctx.g, p) == -1:
                retain = True
            else:
                if ctx.plus_type is None:
                    numerator = (2 * p - 1) ** ctx.h
                    ctx.plus_type = coin(F(numerator, numerator + (p - 2) * p**ctx.h), ctx.rng)
                retain = (not ctx.plus_type) or coin(F(p, 2 * p - 1), ctx.rng)
            if retain:
                zero_modulus *= p
        complement = ctx.n // zero_modulus
        if complement == 1:
            rows.append(0)
        else:
            square = pow(unit(complement, ctx.rng), 2, complement)
            rows.append(zero_modulus * (square * pow(zero_modulus, -1, complement) % complement))
    return tuple(rows)


def _minus_gate(ctx):
    proposal = False
    q = None
    for _ in range(2):
        for p in ctx.ticket():
            if jacobi(ctx.g, p) == -1:
                proposal, q = True, p
    if not proposal:
        return False
    return coin(F(q*q, (2*q-1)*(q-1)), ctx.rng)


def _posterior_plus_probability(values, p):
    nonzero = sum(s % p != 0 for s in values)
    numerator = 1 << nonzero
    return F(numerator, numerator + p - 2)


def _rare_y(values, p, q, rng):
    coincident = coin(_posterior_plus_probability(values, p), rng)
    u = 1 if coincident else rng.randrange(2, p)
    inv_u = pow(u, -1, p)
    inv_p = pow(p, -1, q)
    rows = []
    for s in values:
        if coincident:
            yp = s % p
        else:
            z = pow(rng.randrange(p), 2, p)
            yp = ((1-u)*(1-u*u) + ((1+u)*s-z)*inv_u) % p
        rows.append(yp + p * ((s - yp) * inv_p % q))
    return tuple(rows)


@lru_cache(maxsize=64)
def _pi_bounds(bits):
    """Machin's identity and alternating rational arctangent series."""
    tolerance = F(1, 1 << (bits + 6))

    def atan_inv(a):
        total, j, power = F(0), 0, a
        while True:
            term = F(1, (2*j+1)*power)
            if term <= tolerance:
                other = total + (term if j % 2 == 0 else -term)
                return min(total, other), max(total, other)
            total += term if j % 2 == 0 else -term
            j += 1
            power *= a*a

    lo5, hi5 = atan_inv(5)
    lo239, hi239 = atan_inv(239)
    return 16*lo5-4*hi239, 16*hi5-4*lo239


@lru_cache(maxsize=8192)
def _sin_pi_bounds(r, n, bits):
    """Enclose sin(pi*r/n), 0<=r<=n/2, by alternating series plus Lipschitz."""
    if r == 0:
        return F(0), F(0)
    pi_lo, pi_hi = _pi_bounds(bits + 3)
    x = pi_lo * r / n
    uncertainty = (pi_hi - pi_lo) * r / n
    tolerance = F(1, 1 << (bits + 3))
    total, term, j = F(0), x, 0
    while True:
        if term <= tolerance:
            other = total + (term if j % 2 == 0 else -term)
            return max(F(0), min(total, other)-uncertainty), min(F(1), max(total, other)+uncertainty)
        total += term if j % 2 == 0 else -term
        term *= x*x / ((2*j+2)*(2*j+3))
        j += 1


def fejer_bounds(n, D, e, bits=64):
    """Certified rational enclosure of the Fejer probability of residue e."""
    e %= n
    if D == 1:
        return F(1, n), F(1, n)
    if D == n:
        probability = F(int(e == 0))
        return probability, probability
    if e == 0:
        return F(D, n), F(D, n)
    a = D*e % n
    if a == 0:
        return F(0), F(0)
    r, a = min(e, n-e), min(a, n-a)
    precision = bits + 8*n.bit_length() + 32
    while True:
        nl, nu = _sin_pi_bounds(a, n, precision)
        dl, du = _sin_pi_bounds(r, n, precision)
        if dl > 0:
            lo, hi = nl*nl/(n*D*du*du), nu*nu/(n*D*dl*dl)
            if hi-lo <= F(1, 1 << bits):
                return lo, hi
        precision *= 2


@lru_cache(maxsize=128)
def _envelope(n, D):
    """Disjoint radius bands with a rational pointwise Fejer envelope."""
    # The two pointwise bounds cross at n/(2D). Central mass <=2;
    # the geometric sum of outer envelope masses is <2.
    radius = min((n-1)//2, n//(2*D))
    bands = [(0, radius, F(D, n))]
    start = radius + 1
    while start <= (n-1)//2:
        end = min(2*start-1, (n-1)//2)
        bands.append((start, end, F(n, 4*D*start*start)))
        start = end + 1
    masses = [height * (2*(hi-lo+1) - int(lo == 0)) for lo, hi, height in bands]
    denominator = lcm(*(v.denominator for v in masses))
    weights = [v.numerator * (denominator // v.denominator) for v in masses]
    return tuple(bands), tuple(weights), sum(weights)


def _lazy_accept(n, D, e, envelope, rng, backend):
    if e == 0:
        return coin(F(D, n) / envelope, rng)
    if D*e % n == 0:
        return False
    prefix, digits = 0, 0
    while True:
        prefix = (prefix << 16) + rng.getrandbits(16)
        digits += 16
        low_u, high_u = F(prefix, 1 << digits), F(prefix+1, 1 << digits)
        if backend == "rational":
            low_p, high_p = fejer_bounds(n, D, e, digits + 4*n.bit_length() + 8)
            if high_u <= low_p / envelope:
                return True
            if low_u >= high_p / envelope:
                return False
        elif backend == "flint":
            from flint import arb, fmpq, ctx
            with ctx.workprec(digits + 8*n.bit_length() + 48):
                def ball(x):
                    return arb(fmpq(x.numerator, x.denominator))
                numerator = arb(fmpq(D*e % n, n)).sin_pi()
                denominator = arb(fmpq(e, n)).sin_pi()
                probability = numerator*numerator/(n*D*denominator*denominator)/ball(envelope)
                if probability >= ball(high_u):
                    return True
                if probability <= ball(low_u):
                    return False
        else:
            raise ValueError("backend must be 'rational' or 'flint'")


def fejer_noise(n, D, *, rng=None, backend="rational"):
    """Exact (not dyadically rounded) Fejer draw on an odd cyclic group."""
    if not isinstance(n, int) or n < 3 or n % 2 == 0 or not isinstance(D, int) or not 1 <= D <= n:
        raise ValueError("require odd n>=3 and integer 1<=D<=n")
    if backend not in ("rational", "flint"):
        raise ValueError("backend must be 'rational' or 'flint'")
    rng = random.SystemRandom() if rng is None else rng
    if D == 1:
        return rng.randrange(n)
    if D == n:
        return 0
    bands, weights, total = _envelope(n, D)
    while True:
        chosen = rng.randrange(total)
        for band, weight in zip(bands, weights):
            if chosen < weight:
                lo, hi, height = band
                break
            chosen -= weight
        count = 2*(hi-lo+1) - int(lo == 0)
        index = rng.randrange(count)
        if lo == 0:
            e = index if index <= hi else n-(index-hi)
        else:
            length = hi-lo+1
            e = lo+index if index < length else n-(lo+index-length)
        if _lazy_accept(n, D, e, height, rng, backend):
            return e


def sample(n, g, h, D, *, rng=None, backend="rational", stats=None):
    """Sample the exact promised joint law. `stats` is optional diagnostics.

    Neither factors nor the hidden target bits are accepted as inputs.
    Diagnostics concern the algorithm's work; they are not extra posterior
    observables. They must not be interpreted as latent model outputs.
    """
    if not isinstance(n, int) or n < 9 or n % 2 == 0:
        raise ValueError("n must be an odd distinct-prime semiprime")
    if not isinstance(g, int) or jacobi(g, n) != -1:
        raise ValueError("g must be a unit of Jacobi sign minus")
    if not isinstance(h, int) or h < 1:
        raise ValueError("h must be a positive integer")
    if not isinstance(D, int) or not 1 <= D <= n:
        raise ValueError("D must be a positive integer; D<=negative prime is a promise")
    if backend not in ("rational", "flint"):
        raise ValueError("backend must be 'rational' or 'flint'")
    rng = random.SystemRandom() if rng is None else rng
    ctx = _Context(n, g % n, h, rng, stats)
    values = _values(ctx)
    if D == 1 or not _minus_gate(ctx):
        return Sample(values, tuple(rng.randrange(n) for _ in range(h)))
    ctx.count("rare_noise_banks")
    p, q = ctx.oriented_factors()
    if D > q:
        raise ValueError("input violates D<=negative prime promise")
    ys = _rare_y(values, p, q, rng)
    return Sample(values, tuple((y + fejer_noise(n, D, rng=rng, backend=backend)) % n for y in ys))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("n", type=int)
    parser.add_argument("g", type=int)
    parser.add_argument("h", type=int)
    parser.add_argument("D", type=int)
    parser.add_argument("--seed", type=int)
    parser.add_argument("--backend", choices=("rational", "flint"), default="rational")
    args = parser.parse_args()
    rng = random.Random(args.seed) if args.seed is not None else None
    result = sample(args.n, args.g, args.h, args.D, rng=rng, backend=args.backend)
    print(json.dumps(asdict(result), sort_keys=True))


if __name__ == "__main__":
    main()
