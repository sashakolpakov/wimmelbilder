"""Compare fixed public Jacobi readings at labelled rational-grid addresses.

For an odd auxiliary prime b and j = 0,...,b-1, k = floor(j*N/b).
The local registers are Jacobi(k+c,N) for c=0,1,2. The global one uses
c=floor(sqrt(N)). All combinations are fixed before drawing the inputs.
On the doubled grid the sign modulation (-1)^j moves these base words to
the odd Fourier indices. An odd frequency f corresponds to (f-b)/2 mod b.

The table reports b times the squared normalized Fourier amplitude. The
target is f=1+p+q. The public comparison draws a uniform nonzero x mod b
and uses f=1+x+N/x mod b, with its unique odd lift. The all-bin comparison
averages over every odd frequency. A flat chirp scores exactly 1 throughout.
Means use log2(b) weights within each band and equal weights across disjoint
prime pairs. The standard error uses one target-minus-comparison observation
per pair. The benchmark supplies p and q solely for selecting the target.
"""

import argparse
from math import gcd, isqrt, log2, sqrt
from random import Random

import numpy as np

from score_labelled_rational_grids import jacobi, primes_in_band, public_words


READINGS = (
    "shift 0", "shift 1", "shift 2", "adjacent product", "majority 0,1,2",
    "sqrt shift", "shift 0 times sqrt", "normalized maximum", "flat chirp",
)


def prime_pairs(count, seed):
    """Sample odd primes by rejection in [2^29,2^30), without replacement."""
    rng = Random(seed)
    primes = []
    used = set()
    while len(primes) < 2 * count:
        value = rng.randrange(2**29 + 1, 2**30, 2)
        if value not in used and all(value % d for d in range(3, isqrt(value) + 1, 2)):
            used.add(value)
            primes.append(value)
    return list(zip(primes[::2], primes[1::2]))


def public_power_tables(n, b, symbols):
    """Build every spectral bin using only the public input and grid."""
    first, adjacent = public_words(n, b, symbols)
    addresses = np.arange(b, dtype=np.int64)
    residual = (addresses * (n % b)) % b
    scale = jacobi(b, n)
    second = scale * symbols[b - residual]
    third = scale * symbols[2 * b - residual]
    majority = np.sign(first + second + third)  # zero on an exact tie
    shift = isqrt(n)
    global_word = np.fromiter((jacobi(j * n // b + shift, n) for j in range(b)),
                              dtype=np.int8, count=b)
    words = np.stack((first, second, third, adjacent, majority, global_word,
                      first * global_word))

    for j in (0, 1, b // 2, b - 1):
        k = j * n // b
        x, y, z = (jacobi(k + c, n) for c in (0, 1, 2))
        assert tuple(words[:5, j]) == (x, y, z, x * y, np.sign(x + y + z))
        assert global_word[j] == scale * jacobi(shift * b - int(residual[j]), n)

    # Squared magnitudes here already include the reporting factor b.
    powers = abs(np.fft.fft(words, axis=1)) ** 2 / b
    maximum = powers.max(axis=0)
    maximum_energy = maximum.mean()
    if maximum_energy > 0:
        maximum = maximum / maximum_energy
    return np.vstack((powers, maximum, np.ones(b)))


def sampled_scores(n, factor_sum, grids, symbols):
    scores = np.zeros((len(READINGS), 3))
    total_weight = 0.0
    for b in grids:
        if gcd(n, b) != 1:
            raise ValueError(f"auxiliary prime {b} divides the public input")
        powers = public_power_tables(n, b, symbols)
        inv_two = (b + 1) // 2
        reference = [((1 + x + (n % b) * pow(x, -1, b)) * inv_two) % b
                     for x in range(1, b)]
        # This is the only use of the held-out factor sum. All the tables and
        # the compatible-frequency comparison above are already determined.
        target = (1 + factor_sum - b) // 2 % b
        weight = log2(b)
        scores += weight * np.stack((powers[:, target], powers[:, reference].mean(axis=1),
                                     powers.mean(axis=1)), axis=1)
        total_weight += weight
    return scores / total_weight


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", type=int, default=24)
    parser.add_argument("--seed", type=int, default=20261205)
    parser.add_argument("--bands", type=int, nargs="+", default=[32, 128, 512])
    args = parser.parse_args()
    if args.pairs < 2 or min(args.bands) < 3:
        parser.error("use at least two prime pairs and band starts of at least three")
    bands = [primes_in_band(y) for y in args.bands]
    max_b = max(max(grids) for grids in bands)
    pairs = prime_pairs(args.pairs, args.seed)
    results = []
    for p, q in pairs:
        n = p * q
        symbols = np.fromiter((jacobi(i, n) for i in range(2 * max_b + 1)),
                              dtype=np.int8, count=2 * max_b + 1)
        results.append([sampled_scores(n, p + q, grids, symbols) for grids in bands])
    results = np.asarray(results)
    means = results.mean(axis=0)
    differences = results[:, :, :, 0] - results[:, :, :, 1]
    errors = differences.std(axis=0, ddof=1) / sqrt(args.pairs)

    print(f"seed={args.seed} disjoint_pairs={args.pairs} prime_range=[2^29,2^30)")
    print("  Y grids reading                 target compatible   all-bin   SE(diff)")
    for band, (y, grids) in enumerate(zip(args.bands, bands)):
        for channel, name in enumerate(READINGS):
            target, compatible, all_bin = means[band, channel]
            print(f"{y:3} {len(grids):5} {name:21} {target:8.4f} {compatible:10.4f}"
                  f" {all_bin:9.4f} {errors[band, channel]:10.4f}")


if __name__ == "__main__":
    main()
