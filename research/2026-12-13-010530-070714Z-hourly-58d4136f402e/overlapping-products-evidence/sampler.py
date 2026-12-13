"""Exact finite reference for a common-site product of projected AP intervals.

The public branches take n and two intervals only. After an actual trial divisor
is found, the finite terminal enumerates the circle; the asymptotic article uses
fixed-dimensional exact prefix counts in its place.
"""
from bisect import bisect_right
from dataclasses import dataclass
from fractions import Fraction as F
from math import gcd, isqrt


def floor_sum(n, m, a, b):
    ans = 0
    while True:
        qa, a = divmod(a, m)
        qb, b = divmod(b, m)
        ans += qa * n * (n - 1) // 2 + qb * n
        y = a * n + b
        if y < m:
            return ans
        n, b = divmod(y, m)
        m, a = a, m


@dataclass(frozen=True)
class Interval:
    n: int
    start: int
    stride: int
    length: int

    def __post_init__(self):
        assert self.n > 1 and 0 < self.length < self.n
        assert gcd(self.stride, self.n) == 1

    def has(self, x):
        return ((x - self.start) * pow(self.stride, -1, self.n)) % self.n < self.length

    def draw(self, rng, inside=True):
        j = rng.randrange(self.length) if inside else rng.randrange(self.length, self.n)
        return (self.start + self.stride * j) % self.n

    def s_num(self, x):
        return self.n * int(self.has(x)) - self.length

    def row_count(self, x, p):
        z = ((x - self.start) * pow(self.stride, -1, p)) % p
        return 0 if z >= self.length else 1 + (self.length - 1 - z) // p


def intersection_count(I, J):
    assert I.n == J.n
    n = I.n
    a = (I.stride * pow(J.stride, -1, n)) % n
    b = ((I.start - J.start) * pow(J.stride, -1, n)) % n
    outside = floor_sum(I.length, n, a, b + n - J.length) - floor_sum(I.length, n, a, b)
    return I.length - outside


def ceil_sqrt_fraction(a):
    z = isqrt(a.numerator // a.denominator)
    return z if z * z * a.denominator == a.numerator else z + 1


class PublicProfile:
    def __init__(self, n, I, J):
        assert n == I.n == J.n
        self.n, self.I, self.J = n, I, J
        h, k = I.length, J.length
        self.overlap = intersection_count(I, J)
        c = self.overlap
        cells = [(n-h-k+c, -h, -k), (k-c, -h, n-k),
                 (h-c, n-h, -k), (c, n-h, n-k)]
        assert all(count >= 0 for count, _, _ in cells)
        self.btotal = sum(count * a*a*b*b for count, a, b in cells)
        self.W = F(self.btotal, n**5)
        self.vmax = max(F(h*(n-h), n*n), F(k*(n-k), n*n))
        assert self.W > 0
        self.c = self.W / self.vmax
        self.k0 = ceil_sqrt_fraction(9*self.vmax/self.W)

    def b_num(self, x):
        return self.I.s_num(x) * self.J.s_num(x)

    def q(self, x):
        b = self.b_num(x)
        return F(b*b, self.btotal)

    def lower_parts(self, x, R):
        n = self.n
        a, b = self.I.s_num(x), self.J.s_num(x)
        d = max(0, R*R*abs(a*b) - 2*R*n*(abs(a)+abs(b)) - 4*n*n)
        den = R*R*(R+2*self.k0)**2*self.btotal
        return d*d, den

    def lower(self, x, R):
        return F(*self.lower_parts(x, R))

    def draw_q(self, rng):
        attempts = 0
        while True:
            attempts += 1
            x = self.I.draw(rng, inside=rng.randrange(self.n) < self.n-self.I.length)
            t = self.J.s_num(x)
            if rng.randrange(self.n*self.n) < t*t:
                return x, attempts


class Ticket:
    def __init__(self, rng):
        self.rng, self.value, self.bits = rng, 0, 0

    def below(self, threshold):
        if threshold <= 0:
            return False
        if threshold >= 1:
            return True
        a, b = threshold.numerator, threshold.denominator
        while True:
            if (self.value+1)*b <= a*(1 << self.bits):
                return True
            if self.value*b >= a*(1 << self.bits):
                return False
            self.value = 2*self.value + self.rng.getrandbits(1)
            self.bits += 1


def coin(rng, probability):
    assert 0 <= probability <= 1
    return rng.randrange(probability.denominator) < probability.numerator


class Trial:
    def __init__(self, n):
        self.n, self.next, self.examined = n, 2, 1

    def through(self, R):
        for d in range(self.next, min(R, isqrt(self.n))+1):
            self.examined = d
            if self.n % d == 0:
                return d, self.n//d
        self.next = min(R, isqrt(self.n))+1
        return None


def projected_numerator(I, x, p, q):
    assert p*q == I.n
    return I.n*int(I.has(x)) - p*I.row_count(x, p) - q*I.row_count(x, q) + I.length


class FactoredTerminal:
    """Finite enumerative terminal, called only after the trial search succeeds."""
    def __init__(self, profile, factors):
        p, q = factors
        assert 1 < p < profile.n and p*q == profile.n and p != q
        self.profile, self.factors = profile, factors
        self.weights, self.signs, self.cdf = [], [], []
        total = 0
        for x in range(profile.n):
            f = projected_numerator(profile.I, x, p, q)
            g = projected_numerator(profile.J, x, p, q)
            z = f*g
            weight = z*z
            total += weight
            self.weights.append(weight)
            self.signs.append((z > 0)-(z < 0))
            self.cdf.append(total)
        self.total = total

    def draw(self, rng, last_R=None):
        if not self.total:
            return None, 0
        attempts = 0
        while True:
            attempts += 1
            x = bisect_right(self.cdf, rng.randrange(self.total))
            if last_R is None:
                return x, attempts
            lower = self.profile.lower(x, last_R)
            target = F(self.weights[x], self.total)
            if coin(rng, 1-lower/target):
                return x, attempts


def sample(n, I, J, rng, terminal_cache=None):
    profile = PublicProfile(n, I, J)
    trial = Trial(n)
    R = 2
    while R < 4*profile.k0:
        R *= 2
    factors = trial.through(R)
    q_attempts, last_R = 0, None
    if factors is None:
        x, q_attempts = profile.draw_q(rng)
        ticket = Ticket(rng)
        while True:
            if ticket.below(profile.lower(x, R)/profile.q(x)):
                b = profile.b_num(x)
                return {'x': x, 'sign': (b > 0)-(b < 0), 'branch': 'clear',
                        'R': R, 'trial': trial.examined, 'q_attempts': q_attempts,
                        'residual_attempts': 0, 'ticket_bits': ticket.bits}
            last_R = R
            R *= 2
            factors = trial.through(R)
            if factors is not None:
                break
    key = (I, J, factors)
    if terminal_cache is None:
        terminal_cache = {}
    if key not in terminal_cache:
        terminal_cache[key] = FactoredTerminal(profile, factors)
    terminal = terminal_cache[key]
    x, attempts = terminal.draw(rng, last_R)
    return {'x': x, 'sign': 0 if x is None else terminal.signs[x],
            'branch': 'zero' if x is None else ('direct' if last_R is None else 'residual'),
            'R': R, 'trial': trial.examined, 'q_attempts': q_attempts,
            'residual_attempts': attempts,
            'ticket_bits': 0 if last_R is None else ticket.bits}
