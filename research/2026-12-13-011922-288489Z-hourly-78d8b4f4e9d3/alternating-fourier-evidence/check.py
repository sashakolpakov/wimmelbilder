"""Independent native Fourier, time-intensity sampler, and interval-decoder controls."""
import cmath
import json
import math
import random
from fractions import Fraction as Q


def projected_times_n(values, primes):
    n = len(values)
    margins = []
    for r in primes:
        local = [0] * r
        for x, v in enumerate(values):
            local[x % r] += v
        margins.append(local)
    total = sum(values)
    return [n * v - sum(r * loc[x % r] for r, loc in zip(primes, margins))
            + (len(primes) - 1) * total for x, v in enumerate(values)]


def native(n, primes):
    a = [(-1) ** (x % 2) for x in range(n)]
    pi = projected_times_n(a, primes)
    m = [n * u - v + 1 for u, v in zip(a, pi)]
    f = projected_times_n([m[x] * m[(x + 1) % n] for x in range(n)], primes)
    characters = [cmath.exp(-1j * math.tau * k / n) for k in range(n)]
    scale = max(map(abs, f))
    spectrum = [abs(sum((f[x] / scale) * characters[x * t % n]
                        for x in range(n))) ** 2 for t in range(n)]
    z = sum(spectrum)
    return [v / z for v in spectrum], f


def decode(n, weights, err, denominator):
    cumulative = [0.]
    for v in weights:
        cumulative.append(cumulative[-1] + v)
    intervals = [(0, n)]
    accepted = []
    count = 0
    while intervals:
        a, b = intervals.pop()
        if a + 1 == b:
            accepted.append(a)
            continue
        c = (a + b) // 2
        for u, v in [(a, c), (c, b)]:
            count += 1
            if cumulative[v] - cumulative[u] + err >= 1 / (40 * denominator):
                intervals.append((u, v))
    for t in accepted:
        g = math.gcd(t, n)
        if 1 < g < n:
            return g, count
        s = min(t, n - t)
        for v in (s * s - n, s * s + n):
            if v >= 0 and math.isqrt(v) ** 2 == v:
                g = abs(s - math.isqrt(v))
                if 1 < g < n and n % g == 0:
                    return g, count
    raise AssertionError("No verified split")


def coin(rng, p):
    assert 0 <= p <= 1
    return rng.randrange(p.denominator) < p.numerator


def sample(n, rng):
    x = rng.randrange(n)
    minor = Q((n - 1) ** 2, n * n)
    if math.gcd(x + 1, n) == 1 and coin(rng, minor):
        return x, 0
    p = next(u for u in range(2, math.isqrt(n) + 1) if n % u == 0)
    q = n // p
    def g(x, r):
        return Q((-1) ** (x % r % 2)) - Q(1, r)
    def v(r):
        return 1 - Q(1, r * r)
    def d(r):
        return -(1 - Q(1, r)) ** 2
    z = 2 * (v(p) * v(q) + d(p) * d(q))
    while True:
        x = rng.randrange(n)
        f = g(x, p) * g(x + 1, q) + g(x + 1, p) * g(x, q)
        mass = f * f / z - (minor if math.gcd(x + 1, n) == 1 else 0)
        if coin(rng, mass / 8):
            return x, 1


def main():
    rows = []
    for p, q in [(3, 5), (5, 7), (5, 31), (7, 19), (11, 13), (17, 23), (5, 101)]:
        n = p * q
        weights, f = native(n, [p, q])
        modes = {(a * p + b * q) // 2 % n for a in (-1, 1) for b in (-1, 1)}
        peak = min(weights[t] for t in modes)
        assert peak >= 4 / math.pi ** 4
        z = sum(Q(x, n ** 2) ** 2 for x in f) / n
        v = lambda r: 1 - Q(1, r*r)
        d = lambda r: -(1 - Q(1, r))**2
        assert z == 2 * (v(p) * v(q) + d(p) * d(q))
        for t in range(n):
            k, l = t * pow(q, -1, p) % p, t * pow(p, -1, q) % q
            pred = (abs(cmath.exp(1j * math.tau*k/p) + cmath.exp(1j * math.tau*l/q)) /
                    (n * math.cos(math.pi*k/p) * math.cos(math.pi*l/q))) ** 2 / float(z) if k*l else 0.
            assert abs(weights[t] - pred) < 1.e-11
        c = sum(w * math.cos(math.tau * t / n) for t, w in enumerate(weights))
        assert abs(1 - c - float(Q((n-1)*(p+q), (n+1)*(n+1-p-q)))) < 1.e-11
        for sign in [-1, 1]:
            m = max(0, 1 - (c + sign / (8*n)))
            assert round(m*(n+1)**2 / (n-1+m*(n+1))) == p+q
        draws = [decode(n, weights, s/200, 1) for s in (-1, 1)]
        rows.append(dict(n=n, min_peak=round(peak,8), reads=[d[1] for d in draws]))
    other=[]
    for n, ps in [(175,[5,7]),(385,[5,7,11]),(525,[3,5,7])]:
        weights, _=native(n,ps)
        for t,w in enumerate(weights):
            if w > 1.e-14:
                assert any(math.gcd(t,n) == n//(r*s) for r in ps for s in ps if r<s)
        den=(2*n).bit_length()**2
        other.append(dict(n=n,decodes=[decode(n,weights,s/(200*den),den) for s in (-1,1)]))
    rng=random.Random(20261213)
    samplers=[]
    for n in [35, 1009*1013]:
        samples=[sample(n,rng) for _ in range(256)]
        assert all(0<=x<n for x,_ in samples)
        samplers.append(dict(n=n, draws=len(samples), factor_branches=sum(b for _,b in samples)))
    print(json.dumps(dict(semiprimes=rows,other_inputs=other,physical_sampler=samplers),
                     sort_keys=True, indent=2))
if __name__ == "__main__":
    main()
