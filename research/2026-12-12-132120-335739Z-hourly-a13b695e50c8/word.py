"""Compatible unwrapped native-power bit words on a distinct odd semiprime.

Alexander Kolpakov — Thanksgiving 2026

Each result is the whole word, with neither the physical nor the synthetic
address disclosed. The CLI uses seeded pseudorandom bits for reproducibility.
With independent fair bits, the lazy Arb comparisons sample the exact law.
"""

from argparse import ArgumentParser
from collections import Counter
from contextlib import contextmanager
from fractions import Fraction
from math import gcd, isqrt
from random import Random

from flint import acb, arb, ctx, fmpz
from sympy import integer_nthroot


@contextmanager
def precision(bits):
    previous = ctx.prec
    ctx.prec = bits
    try:
        yield
    finally:
        ctx.prec = previous


def compatible_grid(slopes, offsets):
    """Each ternary slope must have a unique offset, including at prefixes."""
    states = {0: 0}
    for a, b in zip(slopes, offsets, strict=True):
        updated = {}
        for u, v in states.items():
            for sign in (-1, 0, 1):
                key, value = u + sign*a, v + sign*b
                if updated.setdefault(key, value) != value:
                    raise ValueError("incompatible short relation between addresses")
        states = updated
    scale = 4*sum(map(abs, slopes)) + 1
    # Differences have |u| <= 2 sum |a|. This coding is injective even for
    # offsets much larger than n, without iterating over their numerical size.
    positive = {}
    for u, v in states.items():
        for other_u, other_v in states.items():
            du, dv = u - other_u, v - other_v
            code = du + scale*dv
            if code > 0:
                pair = positive.setdefault(code, (du, dv))
                if not du or pair != (du, dv):
                    raise ArithmeticError("spectral encoding collision")
    size = 2*max(positive, default=0) + 1
    symbols = [a + scale*b for a, b in zip(slopes, offsets)]
    return size, positive, symbols


class UniformThreshold:
    def __init__(self, random):
        self.random = random
        self.bits = self.prefix = 0

    def extend(self, count):
        self.prefix = (self.prefix << count) + self.random.getrandbits(count)
        self.bits += count

    def ball_endpoints(self):
        den = fmpz(2)**self.bits
        return arb(self.prefix)/den, arb(self.prefix + 1)/den

    def baseline_gap(self):
        while True:
            self.extend(1)
            den = 1 << self.bits
            gap = max(self.prefix - den//2, den//2 - self.prefix - 1)
            if gap >= 1:
                return Fraction(gap, den)


def compare(threshold, probability, guard_bits):
    """Certify U < probability, keeping all previously read bits of U."""
    while True:
        with precision(guard_bits + 2*threshold.bits):
            point = probability()
            low, high = threshold.ball_endpoints()
            if high < point:
                return True
            if low > point:
                return False
        threshold.extend(8)


def unit_phase(turns):
    return acb(2*turns).exp_pi_i()


def geometric_mean(step, count):
    """Mean of e(j step), 0 <= j < count, without a small sine denominator."""
    length, total = 1, acb(1)
    for bit in bin(count)[3:]:
        half_phase = unit_phase(step*length)
        total *= 1 + half_phase
        length *= 2
        if bit == "1":
            total += half_phase**2
            length += 1
    return total/count


def power_at(turns):
    return ((1 + (2*turns).cos_pi())/2)**2


class WordSampler:
    def __init__(self, n, slopes, offsets, K, ell=1, r=0):
        if not (n > 1 and n % 2 and 0 <= r < ell and 2*ell <= K):
            raise ValueError("require odd n and 0 <= r < ell <= K/2")
        if K < (isqrt(n) + 1)*n.bit_length():
            raise ValueError("K is below the supported polynomial-cost range")
        self.n, self.K, self.ell, self.r = n, K, ell, r
        self.count = 1 + (K-1-r)//ell
        self.slopes, self.offsets = tuple(slopes), tuple(offsets)
        self.H, self.modes, self.symbols = compatible_grid(self.slopes, self.offsets)
        self.us = sorted({abs(u) for u, v in self.modes.values()})
        self.centers = {}
        self.extra = (100 + n.bit_length() + K.bit_length() + self.H.bit_length()
                      + max((abs(a).bit_length() for a in self.slopes), default=0))

    def find_factor(self, margin):
        """On a miss every nonconstant moment has magnitude <= margin."""
        cap = isqrt(self.n)
        for v in self.us:
            den = v*self.ell
            # Geometric bound 1/(2 count ||v ell alpha||), followed by
            # p=n^alpha on the clipped range [0,1/2].
            radius = Fraction((cap+1)*self.n.bit_length(), 2*self.count*den*margin)
            width = -(-radius.numerator//radius.denominator)
            if width >= cap:
                for x in range(2, cap+1):
                    if self.n % x == 0:
                        return x
                raise ValueError("expected a product of two distinct primes")
            if den not in self.centers:
                self.centers[den] = [
                    cap if 2*a >= den else int(integer_nthroot(self.n**a, den)[0])
                    for a in range((den+1)//2+1)
                ]
            for center in self.centers[den]:
                for x in range(max(2,center-width), min(cap,center+width+1)+1):
                    g = gcd(self.n, x)
                    if 1 < g < self.n:
                        return min(g, self.n//g)
        return None

    def acceptance_probability(self, prime, site):
        """Half the positive Fourier density at a synthetic grid site."""
        alpha = arb(prime).log()/arb(self.n).log()
        means = {}
        total = arb(0)
        for code, (u, v) in self.modes.items():
            if u not in means:
                means[u] = geometric_mean(alpha*(u*self.ell), self.count)
            shift = alpha*(u*self.r + v) - arb((code*site) % self.H)/self.H
            total += (unit_phase(shift)*means[u]).real
        return arb(1)/2 + total

    def direct_word(self, prime, random):
        j = self.r + self.ell*random.randrange(self.count)
        def physical(index):
            return power_at(arb(prime).log()/arb(self.n).log()*index)
        return tuple(compare(UniformThreshold(random), lambda: physical(a*j+b), self.extra)
                     for a, b in zip(self.slopes, self.offsets))

    def sample(self, random, stats=None, audit=None):
        stats = stats if stats is not None else Counter()
        m = len(self.modes)  # conjugate pairs, not all signed indices
        if m == 0:
            return (True,)*len(self.slopes)
        prime = self.find_factor(Fraction(1, 8*m))
        if prime:
            stats["initial_factor"] += 1
            return self.direct_word(prime, random)
        while True:
            site = random.randrange(self.H)
            threshold = UniformThreshold(random)
            if prime is None:
                gap = threshold.baseline_gap()
                prime = self.find_factor(gap/(2*m))
                if prime:
                    stats["mid_comparison_factor"] += 1
            if prime:
                accept = compare(threshold, lambda: self.acceptance_probability(prime, site),
                                 self.extra)
            else:
                stats["blind_comparisons"] += 1
                accept = 2*(threshold.prefix+1) <= 1 << threshold.bits
            if audit is not None:
                audit(site, threshold, accept)
            stats["proposals"] += 1
            if accept:
                break
        # All these real comparisons reference a known rational-angle root
        # of unity; only the resulting bits are part of the output.
        return tuple(compare(UniformThreshold(random),
                             lambda: power_at(arb((symbol*site) % self.H)/self.H), self.extra)
                     for symbol in self.symbols)


def diagnostics(trials, supplied_K):
    p, q = 1013, 10007
    n = p*q
    default_K = (isqrt(n)+1)*n.bit_length()
    slopes = (1, 1, 1, 7)
    offsets = (2, 2, 2, 10**32 + 1)
    # The final address cannot participate in a bounded zero-slope relation,
    # and the first three addresses share both a slope and an offset.
    try:
        compatible_grid((1, 2), (0, 1))
    except ValueError:
        pass
    else:
        raise AssertionError("should have rejected the incompatible word")
    toy = WordSampler(15, slopes, offsets, 55, 3, 1)
    with precision(320):
        alpha = arb(3).log()/arb(15).log()
        for site in [0, 1, toy.H//7, toy.H-1]:
            literal = arb(1)/2
            for code, (u, v) in toy.modes.items():
                phase = arb((code*site) % toy.H)/toy.H
                literal += sum((2*(alpha*(u*j + v)-phase)).cos_pi()
                               for j in range(toy.r, toy.K, toy.ell))/toy.count
            assert abs(literal - toy.acceptance_probability(3, site)) < arb(2)**-150
    print("Four literal finite-sum checks passed with certified error below 2^-150.")
    random = Random(20261212)
    for K in ([supplied_K] if supplied_K else
              [default_K, default_K*10, default_K*10000]):
        model = WordSampler(n, slopes, offsets, K, 3, 1)
        stats, counts = Counter(), Counter()
        def audit(site, threshold, accepted):
            with precision(model.extra + 3*threshold.bits + 32):
                true_value = model.acceptance_probability(p, site)
                low, high = threshold.ball_endpoints()
                assert (high < true_value) if accepted else (low > true_value)
        for _ in range(trials):
            counts[model.sample(random, stats, audit)] += 1
        print(f"K={K} Hbits={model.H.bit_length()} signed_modes={2*len(model.modes)+1}",
              f"trials={trials} outcomes={len(counts)}", dict(sorted(stats.items())))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=16)
    parser.add_argument("--K", type=int, help="override the default physical grid lengths")
    args = parser.parse_args()
    diagnostics(args.trials, args.K)
