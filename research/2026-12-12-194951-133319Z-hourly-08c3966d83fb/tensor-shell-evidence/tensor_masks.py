"""Exact index masks for a binary tensor power. No native character oracle is embedded."""

from math import comb


def uniform_parity(size, parity, rng):
    mask = rng.getrandbits(size - 1)
    return mask | ((parity ^ (mask.bit_count() & 1)) << (size - 1))


def weight_counts(size, degree):
    counts = [1] + [0] * size
    for _ in range(degree):
        fresh = [0] * (size + 1)
        for weight, count in enumerate(counts):
            if weight < size:
                fresh[weight + 1] += (size - weight) * count
            if weight:
                fresh[weight - 1] += weight * count
        counts = fresh
    return counts


def residual_counts(size, degree):
    gate_bits = degree // (2 * size)
    stationary_size = 1 << (size - 1)
    total = size ** degree
    raw = weight_counts(size, degree)
    residual = [0] * (size + 1)
    for weight in range(degree % 2, size + 1, 2):
        residual[weight] = ((1 << gate_bits) * stationary_size * raw[weight]
                            - ((1 << gate_bits) - 1) * total * comb(size, weight))
    assert min(residual) >= 0 and sum(residual) == total * stationary_size
    return residual


def sample_mixing(size, degree, rng, counts):
    if size < 1 or degree < 0:
        raise ValueError("positive size and nonnegative degree required")
    if degree == 0 or size == 1:
        return degree & 1
    if size == 2:
        return uniform_parity(size, degree & 1, rng)
    if degree <= 10 * size * size:
        mask = 0
        for _ in range(degree):
            mask ^= 1 << rng.randrange(size)
        counts["direct"] += 1
        return mask
    remaining = degree // (2 * size)
    while remaining:
        counts["gate bits"] += 1
        if rng.getrandbits(1):
            counts["reference"] += 1
            return uniform_parity(size, degree & 1, rng)
        remaining -= 1
    counts["residual"] += 1
    weights = residual_counts(size, degree)
    ticket = rng.randrange(sum(weights))
    for weight, mass in enumerate(weights):
        if ticket < mass:
            return sum(1 << i for i in rng.sample(range(size), weight))
        ticket -= mass
    raise AssertionError("invalid residual mass")


def sample_connected(size, degree, rng, counts):
    if size < 1 or degree < 0:
        raise ValueError("positive size and nonnegative degree required")
    if size == 1 or not degree:
        return degree & 1
    labels = list(range(size))
    components = size
    mask = 0
    used = 0
    while used < degree:
        i, j = rng.randrange(size), rng.randrange(size)
        used += 1
        mask ^= 1 << (i if rng.getrandbits(1) else j)
        old, new = labels[j], labels[i]
        if old != new:
            labels = [new if label == old else label for label in labels]
            components -= 1
            if components == 1:
                mask = uniform_parity(size, degree & 1, rng)
                break
    counts["pairs"] += used
    counts["max pairs"] = max(counts["max pairs"], used)
    return mask
