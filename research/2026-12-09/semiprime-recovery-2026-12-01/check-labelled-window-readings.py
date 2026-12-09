"""Finite checks for labelled-filter-paths-and-window-parity.md."""

from cmath import exp
from fractions import Fraction
from itertools import permutations
from math import gcd, isqrt, pi, prod


def adaptive_intensity_check():
    n, shift = 35, 21
    blank_weights = []
    dark = []
    for k in range(n):
        # Two public signed amplitude vectors, of squared norms 91 and 100.
        banks = ((1, 1, 5, 8), (1, 1, 7, 7))
        first = banks[k % 2]
        for channel, amplitude in enumerate(first):
            a, b, c, d = banks[(channel + k) % 2]
            if channel % 2:
                # A normalized Hadamard recombination of the four channels.
                second = tuple(Fraction(x, 2) for x in (
                    a + b + c + d, a - b + c - d,
                    a + b - c - d, a - b - c + d,
                ))
            else:
                second = (a, b, c, d)
            blank_weights.extend(amplitude**2 * x**2 for x in second)
            dark.extend([gcd(k + shift, n) > 1] * 4)
    total = sum(blank_weights)
    dark_mass = sum(w for w, flag in zip(blank_weights, dark) if flag)
    tv = sum(
        abs(Fraction(w, total) - Fraction(0 if flag else w, total - dark_mass))
        for w, flag in zip(blank_weights, dark)
    ) / 2
    assert tv == Fraction(dark_mass, total)
    ratio = Fraction(100, 91) ** 2
    assert tv <= 11 * ratio / (24 + 11 * ratio)
    return len(dark), tv


def character(x, prime):
    value = pow(x % prime, (prime - 1) // 2, prime)
    return -1 if value == prime - 1 else value


def reference_checks(p, q):
    n = p * q
    cases = 0
    for h in (1, 2, n - 1):
        def difference(k, gap):
            return character(k * (k + gap), p) * int(k % q != 0)

        for m in range(1, min(p, q) + 2):
            acceptance = Fraction()
            for k in range(n):
                sites = [k + j * h for j in range(m)]
                differences = [difference(x, h) for x in sites]
                endpoint = difference(k, m * h)
                interior = all(gcd(x, n) == 1 for x in sites[1:])
                assert prod(differences) == endpoint * interior
                # First average each branch power over b and divide by two.
                symbol_pairs = [
                    (character(x + h, p) * character(x, q),
                     character(x, p) * character(x, q))
                    for x in sites
                ]
                weights = [Fraction(g * g + j * j, 2) for g, j in symbol_pairs]
                eligible = all(gcd(x, n) == 1 for x in sites)
                if m >= 2:
                    flag = all(differences[:-1]) and weights[-1] > 0
                    assert eligible == flag
                acceptance += prod(weights)
                cases += 1
            if m + 1 < p and m < q:
                prediction = Fraction(q - m, q) * (1 - Fraction(3 * m + 1, 4 * p))
                assert acceptance / n == prediction
    return cases


def joint_bits(n, m):
    # This validation oracle pays for every site. It uses no supplied factors.
    flags = [all(gcd(k + j, n) == 1 for j in range(m)) for k in range(n)]
    return [
        sum(flags[k] and flags[(k + d) % n] for k in range(n)) / n
        for d in range(n)
    ]


def tent_candidates(n, correlation):
    """Search the tents using all lags to integrate their means on small cases."""
    size = 1 << ((n // 2).bit_length() - 1)
    starts = list(range(0, n, size))
    phases = [exp(2j * pi * d / n) for d in range(n)]
    scores_checked = 0
    while True:
        kernel = [float(size)] + [
            abs((1 - phases[(d * size) % n]) / (1 - phases[d])) ** 2 / size
            for d in range(1, n)
        ]
        retained = []
        for start in starts:
            center = (start + size // 2) % n
            score = sum(
                weight * phases[(center * d) % n].real * correlation[d]
                for d, weight in enumerate(kernel)
            ) / n
            scores_checked += 1
            if score >= 1 / 320:
                retained.append(start)
        if size == 1:
            return retained, scores_checked
        size //= 2
        starts = [
            child for a in retained for child in (a, a + size) if child < n
        ]


def dark_parity_means(n):
    # One photon bin is dark when its gcd is greater than one.
    signs = [-1 if gcd(x, n) > 1 else 1 for x in range(n)]
    sums = [0] * (2 * n)
    for start in range(n):
        product = 1
        for width in range(2 * n):
            sums[width] += product
            product *= signs[(start + width) % n]
    return [total / n for total in sums]


def sums_to_factors(n, frequencies):
    factors = set()
    for v in frequencies:
        for adjustment in (-3, -1, 1, 3):
            candidate_sum = (v + adjustment) % (2 * n)
            discriminant = candidate_sum ** 2 - 4 * n
            if discriminant < 0:
                continue
            r = isqrt(discriminant)
            if r * r != discriminant or (candidate_sum + r) % 2:
                continue
            candidate = (candidate_sum + r) // 2
            if 1 < candidate < n and n % candidate == 0:
                factors.update((candidate, n // candidate))
    return factors


def sampled_dark_demo(n, draws=65536, seed=7572):
    """Small-instance experiment. Materializing the test oracle costs O(N)."""
    import numpy as np

    order = 2 * n
    rng = np.random.default_rng(seed)
    dark = np.array([gcd(k, n) > 1 for k in range(order)])
    prefix = np.ones(order, dtype=np.int8)
    prefix[1:] = np.cumprod(np.where(dark[1:], -1, 1), dtype=np.int8)

    def parity_readings(lags):
        starts = rng.integers(0, n, size=len(lags))
        return prefix[starts] * prefix[(starts + lags) % order]

    # Use full arrays to check the finite experiment; the proof gives a
    # dyadic proposal and evaluations at retained centers for large N.
    size = 1 << (n.bit_length() - 1)
    starts = np.arange(0, order, size)
    distances = np.arange(1, order, dtype=np.int64)
    denominator = np.sin(np.pi * distances / order)
    queries = 0
    while True:
        kernel = np.empty(order)
        kernel[0] = size
        numerator = np.sin(np.pi * ((distances * size) % order) / order)
        kernel[1:] = (numerator / denominator) ** 2 / size
        lags = rng.choice(order, draws, p=kernel / kernel.sum())
        values = parity_readings(lags)
        queries += draws
        observed = np.bincount(lags, weights=values, minlength=order) / draws
        centers = (starts + size // 2) % order
        scores = np.fft.rfft(observed).real
        retained = starts[scores[np.minimum(centers, order - centers)] >= 1 / 320]
        if size == 1:
            result = sums_to_factors(n, map(int, retained))
            print(f"Anonymous parity bits N={n}, factors={sorted(result)}, "
                  f"calls={queries}, retained bins={len(retained)}")
            return result
        size //= 2
        starts = np.sort(np.concatenate((retained, retained + size)))
        starts = starts[starts < order]


def run():
    leaves, distance = adaptive_intensity_check()
    print(f"Adaptive filter check: {leaves} address/path outcomes, TV={distance}")
    counts = sum(reference_checks(p, q) for p, q in permutations((3, 5, 7, 11), 2))
    print(f"Endpoint products and brightness checks: {counts} addresses/widths/steps")
    for n in (15, 21, 35, 77, 143, 221):
        found = set()
        tests = 0
        m = 1
        while m <= n // 2:
            bins, visited = tent_candidates(n, joint_bits(n, m))
            found.update({gcd(v, n) for v in bins} - {1, n})
            tests += visited
            m *= 2
        assert len(found) == 2 and prod(found) == n
        print(f"N={n}, recovered={sorted(found)}, tent means checked={tests}")
    for n in (15, 35, 77, 143, 221, 323, 589):
        means = dark_parity_means(n)
        assert all(means[m + n] == -means[m] for m in range(n))
        bins, visited = tent_candidates(2 * n, means)
        factors = sums_to_factors(n, bins)
        assert len(factors) == 2 and prod(factors) == n
        s = sum(factors)
        nearby_power = max(
            sum(y * exp(-2j * pi * (s + j) * m / (2 * n))
                for m, y in enumerate(means)).real / (2 * n)
            for j in (-3, -1, 1, 3)
        )
        assert nearby_power > 1 / 80
        print(f"Dark parity N={n}, recovered={sorted(factors)}, "
              f"nearby power={nearby_power:.4f}, tent means checked={visited}")


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sample-parity", type=int, metavar="N",
                        help="try noisy anonymous parity readings on a small semiprime")
    args = parser.parse_args()
    if args.sample_parity is None:
        run()
    elif not 3 <= args.sample_parity <= 1_000_000:
        parser.error("the dense small-instance demo supports 3 <= N <= 1000000")
    else:
        sampled_dark_demo(args.sample_parity)
