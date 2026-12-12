"""Integer checks of the public encoding; FLINT certifies the fixture primes."""
from bisect import bisect_left, bisect_right
from cmath import exp
from math import gcd, isqrt, pi
from random import Random
import json
from flint import fmpz


def divisors(v):
    small = [x for x in range(1, isqrt(v) + 1) if v % x == 0]
    return small + [v // x for x in reversed(small) if x * x != v]


def ceildiv(a, b):
    return -(-a // b)


def draw_prime(lo, hi, rng, excluded=None):
    for _ in range(10000):
        z = rng.randrange(lo, hi + 1)
        if z != excluded and fmpz(z).is_prime():
            return z
    raise ValueError("fixture prime draw exhausted")


def ticket(v, a, b, Y, rng):
    H = Y // (100 * v**5)
    assert H >= 100
    r = draw_prime(Y, 2 * Y, rng)
    high_s = r * (v * a - 1) * (v * b + 1) // v**3
    low_s = ceildiv(r * (v * a - 1) * (v * b + 1), v**3) - H
    s = draw_prime(low_s, high_s, rng, r)
    low_t = ceildiv(r * (a + b), 2)
    high_t = (r * (a + b)) // 2 + H
    return r, s, low_t, high_t


def physical_count(v, vdivs, r, s, t):
    w = v * r * s
    assert v < min(r, s) and w <= t * t < 2 * w
    return sum(1 for x in vdivs for z in (x, r*x, s*x, r*s*x)
               if z < w // z and z + w // z <= 2*t)


def check_intervals():
    rng = Random(12121431)
    rows = {"intervals": 0, "tickets": 0, "empty": 0, "positive": 0, "multi": 0,
            "singleton": 0, "left_1": 0, "right_v": 0, "s_lt_r": 0, "s_gt_r": 0}
    for v in (5, 9, 15, 25, 35, 45, 49, 75, 105):
        dvs = divisors(v)
        for a in range(1, v + 1):
            for b in range(a, min(v, 2*a) + 1):
                r, s, lo, hi = ticket(v, a, b, 2**56, rng)
                want = bisect_right(dvs, b) - bisect_left(dvs, a)
                for t in (lo, hi, rng.randint(lo, hi)):
                    assert physical_count(v, dvs, r, s, t) == want
                    rows["tickets"] += 1
                rows["intervals"] += 1
                for key, condition in (("empty", want == 0), ("positive", want > 0),
                                       ("multi", want > 1), ("singleton", a == b),
                                       ("left_1", a == 1), ("right_v", b == v),
                                       ("s_lt_r", s < r), ("s_gt_r", s > r)):
                    rows[key] += condition
    return rows


def literal_fourier():
    rows = {"checks": 0, "zero_bits": 0, "one_bits": 0, "max_error": 0}
    for w in (15, 21, 35, 45, 55, 77, 85, 91, 99, 105):
        for t in range(isqrt(w) + 1, isqrt(2*w-1) + 1):
            count = sum(d < w//d and d+w//d <= 2*t for d in divisors(w))
            actual = sum(abs(sum((1 if z%2 == 0 else -1) *
                                  exp(2j*pi*((h*z*z)%w)/w) for z in range(-t, t+1)))**2
                         for h in range(w))/w
            err = abs(actual-(1+4*t-8*count))
            assert err < 1e-9 and (actual < 1+4*t-4) == bool(count)
            rows["max_error"] = max(rows["max_error"], err)
            rows["checks"] += 1
            rows["one_bits" if count else "zero_bits"] += 1
    rows["max_error"] = float(format(rows["max_error"], ".4g"))
    return rows


def client(n, lo, hi, excluded, query):
    calls = 0
    for end in sorted(set(excluded) | {hi+1}):
        if lo < end:
            calls += 1
            if query(lo, end-1):
                left, right = lo, end-1
                while left < right:
                    mid = (left + right)//2
                    calls += 1
                    if query(left, mid):
                        right = mid
                    else:
                        left = mid+1
                factor = gcd(n, left)
                assert 1 < factor < n and n % factor == 0
                return factor, calls
        lo = end+1
    raise AssertionError("fixture search exhausted")


def factor_clients():
    rng = Random(12121432)
    rows = []
    for n in (55, 125, 77, 143, 175):
        pad = 3**6
        v = n*pad
        dvs = divisors(v)   # Only the independent measurement and validation use this table.
        J = isqrt(3*v//2)
        H = isqrt(J*J-v)
        lo, hi = J-H, J+H
        excluded = {z for d in divisors(pad) for z in (d, v//d) if lo <= z <= hi}
        assert excluded == {d for d in dvs if lo <= d <= hi and gcd(d, n) in (1, n)}
        def bit(a, b):
            r, s, low, high = ticket(v, a, b, 2**(5*v.bit_length()+24), rng)
            t = rng.randint(low, high)
            return physical_count(v, dvs, r, s, t) > 0
        factor, calls = client(n, lo, hi, excluded, bit)
        rows.append(dict(n=n, factor=factor, calls=calls, deleted=len(excluded),
                         useful=sum(lo <= d <= hi and 1 < gcd(n, d) < n for d in dvs)))
    return rows


if __name__ == "__main__":
    print(json.dumps({"intervals":check_intervals(), "fourier":literal_fourier(),
                      "binary_clients":factor_clients()}, indent=2, sort_keys=True))
