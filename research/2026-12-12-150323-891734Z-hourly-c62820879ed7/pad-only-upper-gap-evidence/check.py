"""Exact controls and a pad-only upper-site reference implementation."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from math import gcd
import json
import random


class PadGap:
    def __init__(self, n, pad, address):
        self.modulus = n * pad
        self.pad = pad
        self.address = address
        self.radius = (self.modulus + address - 1) // address
        small = [u for u in range(1, min(pad, 2 * self.radius) + 1) if pad % u == 0]
        self.upper = self.modulus // max(u for u in small if u < self.radius)
        larger = [u for u in small if u >= self.radius]
        self.lower = self.modulus // min(larger) if larger else None

    def accepts(self, x):
        if self.lower is not None:
            return self.lower <= x < self.upper
        if not 0 <= x < self.upper:
            return False
        if x == 0:
            return self.pad < self.radius
        if x >= self.address:
            return True
        stop = min(self.pad, (self.modulus - 1) // x)
        return all(self.pad % u for u in range(self.radius, stop + 1))

    def draw(self, rng):
        if self.lower is not None:
            return rng.randrange(self.lower, self.upper)
        while True:
            candidate = rng.randrange(self.upper)
            if self.accepts(candidate):
                return candidate


@cache
def divisors(k):
    return [u for u in range(1, k + 1) if k % u == 0]


def endpoints(candidates, t):
    return max(x for x in candidates if x <= t), min(x for x in candidates if x > t)


def exact_gap(n, pad, t, pad_only):
    modulus = n * pad
    candidates = [0] + [modulus // u for u in divisors(pad)] if pad_only else divisors(modulus)
    return endpoints(candidates, t)


def two_stage(n, pad_only):
    lo, hi = exact_gap(n, 2, n - 1, pad_only)
    weights = Counter(int(5 * x < n) for x in range(lo, hi))
    out = {}
    for bit, count in weights.items():
        pad, t = (1, n - 1) if bit else (3, n - 2)
        lower, upper = exact_gap(n, pad, t, pad_only)
        weight = Q(count, (hi - lo) * (upper - lower))
        out.update({(bit, x): weight for x in range(lower, upper)})
    assert sum(out.values()) == 1
    return out


def main():
    native = (9, 25, 35, 49, 55, 77, 105)
    pads = (1, 2, 3, 4, 5, 7, 10)
    seed = 20261212
    rng = random.Random(seed)
    counter = Counter()
    sharp = []
    adaptive = []
    samples = []
    max_tv = Q()
    max_ratio = Q()
    for n in native:
        p = divisors(n)[1]
        for pad in pads:
            modulus = n * pad
            first_address = modulus // p + 1
            for t in range(first_address, modulus):
                counter["addresses"] += 1
                counter["shared_prime_addresses"] += int(gcd(n, pad) > 1)
                lower, upper = exact_gap(n, pad, t, False)
                ref_lower, ref_upper = exact_gap(n, pad, t, True)
                assert upper == ref_upper and ref_lower <= lower <= t < upper
                if ref_lower < lower:
                    assert lower <= modulus // p and pad % (modulus // lower) != 0
                    counter["lower_changed"] += 1
                tv = Q(lower - ref_lower, upper - ref_lower)
                bound = Q(modulus, t * p)
                assert tv <= bound < 1
                max_tv = max(max_tv, tv)
                max_ratio = max(max_ratio, tv / bound)
                gap = PadGap(n, pad, t)
                assert gap.upper == ref_upper
                if gap.lower is None:
                    counter["rejection_branch"] += 1
                    assert 2 * ref_lower < t
                else:
                    assert gap.lower == ref_lower
                    counter["direct_branch"] += 1
                for x in range(upper):
                    assert gap.accepts(x) == (ref_lower <= x)
                counter["site_decisions"] += upper
                counter["zero_admitted"] += int(gap.accepts(0))
            for t in [first_address, modulus - 1]:
                gap = PadGap(n, pad, t)
                lo, hi = exact_gap(n, pad, t, True)
                for _ in range(12):
                    sample = gap.draw(rng)
                    assert lo <= sample < hi
                    samples.append(sample)
        for r in (2, 3, 5, 7):
            if r < p and n * r < (n - 1) * p:
                d, e = exact_gap(n, r, n - 1, False)
                d0, e0 = exact_gap(n, r, n - 1, True)
                assert (d0, d, e0, e) == (0, n * r // p, n, n)
                assert Q(d - d0, e - d0) == Q(r, p)
                sharp.append([n, r, str(Q(r, p))])
    for n in (25, 35, 49, 77):
        p = divisors(n)[1]
        real, reference = two_stage(n, False), two_stage(n, True)
        tv = sum(abs(real.get(key, 0) - reference.get(key, 0))
                 for key in real.keys() | reference.keys()) / 2
        bound = (Q(2 * n, n - 1) + Q(3 * n, n - 2)) / p
        assert tv <= bound and 3 * n < p * (n - 2)
        adaptive.append([n, str(tv), str(bound)])
    print(json.dumps({
        "seed": seed, "counts": dict(counter), "max_tv": str(max_tv),
        "max_fraction_of_bound": str(max_ratio), "sharp_cases": sharp,
        "two_stage": adaptive, "seeded_draws": len(samples),
        "draw_digest": sha256(json.dumps(samples, separators=(",", ":")).encode()).hexdigest()
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
