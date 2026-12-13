"""Exact Born sampling from a projected arithmetic interval on n=pq."""
from fractions import Fraction as Q
from math import gcd


class Ticket:
    def __init__(self, rng):
        self.rng = rng
        self.numerator = 0
        self.denominator = 1

    def below(self, threshold):
        a, b = threshold.numerator, threshold.denominator
        while True:
            if (self.numerator + 1) * b <= a * self.denominator:
                return True
            if self.numerator * b >= a * self.denominator:
                return False
            self.numerator = self.numerator * 2 + self.rng.randrange(2)
            self.denominator *= 2


def choose(weights, rng):
    draw = rng.randrange(sum(weights))
    for i, weight in enumerate(weights):
        if draw < weight:
            return i
        draw -= weight
    raise AssertionError("invalid weights")


def row_squares(length, modulus):
    t, r = divmod(length, modulus)
    return r * (t + 1)**2 + (modulus - r) * t*t


def row_count(length, modulus, site):
    t, r = divmod(length, modulus)
    return t + int(site % modulus < r)


def local_proposal(length, modulus, other, rng):
    t, r = divmod(length, modulus)
    group = choose((r * (t+1)**2, (modulus-r) * t*t), rng)
    base = rng.randrange(r) if group == 0 else r + rng.randrange(modulus-r)
    return base + modulus * rng.randrange(other)


def norm_squared(n, p, q, length):
    r, s = length % p, length % q
    return Q(length*(n-length) - r*(p-r) - s*(q-s), n*n)


def values(n, p, q, length, x):
    mean = Q(length, n)
    first = int(x < length)
    row = Q(row_count(length, p, x), q)
    column = Q(row_count(length, q, x), p)
    amplitude = first - row - column + mean
    envelope = 4 * (first + row*row + column*column + mean*mean)
    return amplitude, envelope


def lower_amplitude(baseline, clearance):
    if clearance < 1:
        return Q(0)
    return max(Q(0), abs(baseline) - Q(2, clearance))


def residual(n, p, q, length, last_clear, rng):
    """Sample the missing subprobability using a four-term mixture."""
    mean = Q(length,n)
    variance = mean * (1-mean)
    energy = norm_squared(n,p,q,length)
    weights = (length*n, p*row_squares(length,p),
               q*row_squares(length,q), length*length)
    tries = 0
    while True:
        tries += 1
        component = choose(weights, rng)
        if component == 0:
            x = rng.randrange(length)
        elif component == 1:
            x = local_proposal(length,p,q,rng)
        elif component == 2:
            x = local_proposal(length,q,p,rng)
        else:
            x = rng.randrange(n)
        amplitude, envelope = values(n,p,q,length,x)
        lower = lower_amplitude(int(x<length)-mean,last_clear)
        threshold = (amplitude*amplitude - energy*lower*lower/variance) / envelope
        assert 0 <= threshold <= 1
        if rng.randrange(threshold.denominator) < threshold.numerator:
            return x, tries


def draw(n, length, stride, offset, rng):
    """Input n is promised to be a product of two distinct odd primes."""
    assert 0 < length < n and gcd(stride,n) == 1
    if 2*length > n:
        offset = (offset + length*stride) % n
        length = n - length
    mean = Q(length,n)
    inside = rng.randrange(n) < n-length
    x = rng.randrange(length) if inside else length + rng.randrange(n-length)
    baseline = int(inside) - mean
    ticket = Ticket(rng)
    last_clear, radius = 0, 2
    while True:
        for divisor in range(max(2,last_clear+1),radius+1):
            if n % divisor == 0:
                y, tries = residual(n,divisor,n//divisor,length,last_clear,rng)
                return (offset+stride*y)%n, {"path":"residual","last_trial":divisor,
                                              "clearance":last_clear,"proposals":tries}
        lower = lower_amplitude(baseline,radius)
        if ticket.below((lower / baseline)**2):
            return (offset+stride*x)%n, {"path":"clear","last_trial":radius,
                                         "clearance":radius,"proposals":0}
        last_clear, radius = radius, 2*radius
