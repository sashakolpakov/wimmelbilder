"""Bare-input sampler for one raw or fair-filled Legendre observation.

Requires python-flint. The default complete factoring backend is FLINT, with
verified prime factors. The theoretical expected bound uses Lenstra–Pomerance.
An RNG must provide randrange and getrandbits. SystemRandom is the default.
"""
from fractions import Fraction
from math import gcd, isqrt, prod
from random import SystemRandom
from flint import arb, ctx, fmpq, fmpz, fmpz_mod_poly_ctx


def character(x, p):
    return int(fmpz(x).jacobi(p))


def ceil_quarter_root(n):
    return isqrt(isqrt(n - 1)) + 1


def coin(rng, probability):
    return rng.randrange(probability.denominator) < probability.numerator


def bump(stats, key, amount=1):
    stats[key] = stats.get(key, 0) + amount


def factorial_mod(n, limit):
    if limit < 2:
        return 1
    ring = fmpz_mod_poly_ctx(n)
    x = ring.gen()
    width = isqrt(limit - 1) + 1
    polys = [x + i for i in range(1, width + 1)]
    while len(polys) > 1:
        merged = [polys[i] * polys[i+1] for i in range(0, len(polys)-1, 2)]
        if len(polys) % 2:
            merged.append(polys[-1])
        polys = merged
    end = limit - limit % width
    values = polys[0].multipoint_evaluate(list(range(0, end, width)))
    acc = 1
    for value in values:
        acc = (acc * int(value)) % n
    for value in range(end + 1, limit + 1):
        acc = (acc * value) % n
    return acc


def zero_probability(p, start, step, length):
    root = (-start * pow(step, -1, p)) % p
    hits = (length + p - 1 - root) // p
    return Fraction(hits, length)


def zero_flag(n, start, step, length, rng, stats):
    cap = isqrt(n)
    last = cap.bit_length() - 1
    denominator = length << last
    ticket = 1 + rng.randrange(denominator)
    for j in range(1, last + 1):
        gate = min(Fraction(1), Fraction(1, 1 << j) + Fraction(1, length))
        if ticket * gate.denominator > denominator * gate.numerator:
            break
        lo, hi = 1 << j, min(cap, (1 << (j + 1)) - 1)
        bump(stats, "zero_band_tests")
        if gcd(factorial_mod(n, hi), n) == 1:
            continue
        while lo < hi:
            middle = (lo + hi) // 2
            if gcd(factorial_mod(n, middle), n) > 1:
                hi = middle
            else:
                lo = middle + 1
        bump(stats, "zero_prime_discoveries")
        return coin(rng, zero_probability(lo, start, step, length) / gate)
    return False


def harmonic_mean(p, start, step, length, h):
    """Certified signed contribution, with the conjugate frequency paired."""
    u = length % p
    if not u or h > (p - 1) // 2:
        return arb(0)
    b = (start * pow(step, -1, p)) % p
    phase = arb(fmpq(h * (2*b + u - 1) % (2*p), p))
    osc = phase.cos_pi() if p % 4 == 1 else phase.sin_pi()
    top = arb(fmpq(h*u % (2*p), p)).sin_pi()
    bottom = arb(fmpq(h, p)).sin_pi()
    return 2*character(step, p)*character(h, p)*osc*top/(length*arb(p).sqrt()*bottom)


def spectral_sign(p, start, step, length, denominator, rng, stats, audit):
    """One bounded cosine/sine coin, using one retained uniform ticket."""
    bands = ((p - 1) // 2).bit_length()
    width = 1 << rng.randrange(bands)
    h = width + rng.randrange(width)
    if h > (p - 1) // 2:
        bump(stats, "frequency_overshoots")
    prefix = bits = 0
    scale = Fraction(bands * width, 1) / denominator
    while True:
        prefix = (prefix << 16) + rng.getrandbits(16)
        bits += 16
        precision = 3*(p.bit_length() + length.bit_length() + bits) + 48
        while True:
            with ctx.workprec(precision):
                mass = (1 + harmonic_mean(p,start,step,length,h)
                        * arb(fmpq(scale.numerator,scale.denominator))) / 2
                if mass.rad() <= arb(2)**(-bits-4):
                    left = arb(fmpq(prefix,1<<bits))
                    right = arb(fmpq(prefix+1,1<<bits))
                    answer = 1 if right <= mass else -1 if left >= mass else 0
                    break
            precision *= 2
        if answer:
            bump(stats, "spectral_coins")
            bump(stats, "retained_ticket_bits", bits)
            if audit:
                audit(p,start,step,length,h,scale,prefix,bits,answer)
            return answer


def verified_least(n, factor):
    factors = factor(n) if factor else fmpz(n).factor()
    pairs = [(int(p), int(e)) for p, e in factors]
    if (not pairs or any(e <= 0 or not fmpz(p).is_prime() for p,e in pairs)
            or prod(p**e for p,e in pairs) != n):
        raise ValueError("The factoring backend returned an incomplete factorization")
    return min(p for p,e in pairs)


def sample(n, start, step, length, *, raw=False, rng=None, factor=None,
           stats=None, audit=None):
    """X = start + step*j, 0 <= j < length. Fold any character shift into start."""
    if n < 9 or n % 2 == 0 or fmpz(n).is_prime():
        raise ValueError("n must be odd and composite")
    divisor = gcd(step, n)
    if divisor != 1:
        raise ValueError(f"The progression step has gcd {divisor} with n")
    if length < 1:
        raise ValueError("The progression must be nonempty")
    if rng is None:
        rng = SystemRandom()
    if stats is None:
        stats = {}
    if raw and length >= 2 and zero_flag(n,start,step,length,rng,stats):
        bump(stats, "raw_zeros")
        return 0
    L = (2*n - 1).bit_length()
    gate = min(Fraction(1), Fraction(2*ceil_quarter_root(n)*L, length))
    if not coin(rng, gate):
        bump(stats, "fair_baselines")
        return 1 if rng.getrandbits(1) else -1
    bump(stats, "full_factor_calls")
    p = verified_least(n, factor)
    if gate == 1:
        while True:
            sign = character(start + step*rng.randrange(length), p)
            if sign or (raw and length == 1):
                return sign
            if not raw:
                return 1 if rng.getrandbits(1) else -1
    nonzero = 1-zero_probability(p,start,step,length) if raw else Fraction(1)
    return spectral_sign(p,start,step,length,gate*nonzero,rng,stats,audit)
