"""Exact factored interval and positive first-deviation samples. Requires python-flint."""
from collections import Counter
from math import isqrt, prod
from secrets import SystemRandom
from flint import fmpz


def ceil_div(a, b):
    return -(-a // b)


def ceil_sqrt_ratio(a, b):
    lower = isqrt(a // b)
    return lower if lower * lower * b == a else lower + 1


def is_prime(n):
    return n >= 2 and bool(fmpz(n).is_prime())


def trial_factors(n):
    factors = []
    p = 2
    while p * p <= n:
        while n % p == 0:
            factors.append(p)
            n //= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        factors.append(n)
    return factors


def factored_through(limit, rng):
    """Kalai's uniform factored law on 1,...,limit."""
    while True:
        s = limit
        x = 1
        fs = []
        while s > 1:
            s = rng.randrange(1, s + 1)
            if is_prime(s):
                x *= s
                fs.append(s)
                if x > limit:
                    break
        if x <= limit and rng.randrange(limit) < x:
            return x, sorted(fs)


def factored_broad(lo, hi, rng):
    while True:
        x, fs = factored_through(hi, rng)
        if x >= lo:
            return x, fs


def canonical_test(m_factors, r, y):
    if r > y and is_prime(r):
        if not m_factors or m_factors[-1] <= r:
            return "largest_prime", sorted([*m_factors, r])
        return None
    if r < y or r > y * y or (m_factors and m_factors[-1] > y):
        return None
    r_factors = trial_factors(r)
    if (r_factors[-1] > y or r // r_factors[-1] >= y or
            (m_factors and r_factors[-1] > m_factors[0])):
        return None
    return "smooth_prefix", [*r_factors, *m_factors]


def factored_interval(a, h, rng=None, stats=None):
    """Uniform [a,a+h] for integers a>=1, 1<=h<=a."""
    if not 1 <= h <= a:
        raise ValueError("Need 1 <= h <= a")
    rng = SystemRandom() if rng is None else rng
    y = ceil_div(4 * (a + h), h)
    if a <= 2 * y*y:
        x = rng.randrange(a, a + h + 1)
        if stats is not None:
            stats["direct"] += 1
        return x, trial_factors(x)
    while True:
        if stats is not None:
            stats["interval_proposals"] += 1
        base = 1 << rng.randrange(h.bit_length())
        m, m_factors = factored_broad(base, 2*base-1, rng)
        size = 1 + h // base
        r = ceil_div(a, m) + rng.randrange(size)
        if m*r > a+h or r < y or rng.randrange(2*h) >= base*size:
            continue
        checked = canonical_test(m_factors, r, y)
        if checked is not None:
            branch, factors = checked
            if stats is not None:
                stats[branch] += 1
            return m*r, factors


def divisors(factors):
    ds = [1]
    for p, multiplicity in Counter(factors).items():
        saved = ds[:]
        power = 1
        for _ in range(multiplicity):
            power *= p
            ds.extend(d*power for d in saved)
    return ds


def positive_reading(x, numerator, denominator, rng=None, stats=None):
    """Return (w,j,factors,smaller_witness). Assumes the specified shell is nonempty."""
    if x < 1 or not 0 < 4*numerator <= denominator:
        raise ValueError("Need x>=1 and rational width in (0,1/4]")
    rng = SystemRandom() if rng is None else rng
    p = ceil_sqrt_ratio(x, 1)
    gap = ceil_sqrt_ratio(16*p*p*numerator, denominator)
    offsets = ceil_div(2*p*numerator, denominator) + 2
    # For small/very thin requests decide emptiness explicitly; this branch
    # is bounded in x under the promised width for each fixed width constant.
    if p*numerator < 40*denominator or p < 100:
        eligible = []
        for w in range(x + (x % 2 == 0), 2*x, 2):
            sw = isqrt(w)
            if sw*sw == w:
                continue
            fs = trial_factors(w)
            ds = [d for d in divisors(fs) if d*d < w]
            for j in range(sw+1, isqrt(w*(denominator+numerator)//denominator)+1):
                witnesses = [d for d in ds if d+w//d <= 2*j]
                if witnesses:
                    eligible.append((w,j,fs,witnesses))
        if not eligible:
            raise ValueError("The positive shell is empty")
        w,j,fs,ds = rng.choice(eligible)
        return w,j,fs,rng.choice(ds)
    while True:
        if stats is not None:
            stats["rectangle_proposals"] += 1
        d, df = factored_broad(max(1, p//2), 2*p, rng)
        if gap == 1:
            e = d+1
            ef = trial_factors(e)
        elif gap-1 <= d+1:
            e, ef = factored_interval(d+1, gap-1, rng, stats)
        else:
            e, ef = factored_broad(d+1, d+gap, rng)
        w = d*e
        sw = isqrt(w)
        j = sw+1+rng.randrange(offsets)
        if not (x <= w < 2*x and w%2 and sw*sw != w and
                j*j*denominator <= w*(numerator+denominator) and d+e <= 2*j):
            continue
        fs = sorted(df+ef)
        count = sum(v*v < w and v+w//v <= 2*j for v in divisors(fs))
        if rng.randrange(count) == 0:
            return w,j,fs,d
