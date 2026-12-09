"""Count distinguishing exposures for two equal-flux strips one pixel apart."""

from pathlib import Path

import numpy as np
from scipy.stats import poisson


WIDTH = 7571
STRIP = 64
WINDOWS = (64, 256)
STRIDE = 4679


def minimum_windows(bits, wrap=True):
    """Minimum sums for every allowed start, along axis zero."""
    extended = np.concatenate((bits, bits[: max(WINDOWS) - 1])) if wrap else bits
    prefix = np.empty((len(extended) + 1,) + bits.shape[1:], dtype=np.int32)
    prefix[0] = 0
    np.cumsum(extended, axis=0, dtype=np.int32, out=prefix[1:])
    scores = []
    for m in WINDOWS:
        count = len(bits) if wrap else len(bits) - m + 1
        scores.append(int((prefix[m : m + count] - prefix[:count]).min()))
    return scores


def photon_separation(light, adjacent):
    # Differing endpoints change the open length by one cell. Rationalize
    # the difference of square roots to avoid subtractive cancellation.
    weights = 100 / (np.sqrt(np.arange(STRIP)) + np.sqrt(np.arange(1, STRIP + 1)))**2
    common = np.minimum(np.minimum(light, adjacent), STRIP - 1)
    return np.where(light == adjacent, 0, weights[common])


def hidden_jitter_table():
    """Per-read negative twice log affinity for a 0.1, 0.8, 0.1 shift mixture."""
    pmfs = poisson.pmf(np.arange(8001), 100 * np.arange(STRIP + 1)[:, None])
    table = np.full((STRIP + 1, 3, 3, 3), np.nan)
    for a in range(STRIP + 1):
        for b in range(max(0, a - 1), min(STRIP, a + 1) + 1):
            for c in range(max(0, b - 1), min(STRIP, b + 1) + 1):
                root_left = np.sqrt(0.1 * pmfs[a] + 0.8 * pmfs[b] + 0.1 * pmfs[c])
                for d in range(max(0, c - 1), min(STRIP, c + 1) + 1):
                    root_right = np.sqrt(0.1 * pmfs[b] + 0.8 * pmfs[c] + 0.1 * pmfs[d])
                    squared = np.square(root_left - root_right).sum()
                    table[a, b - a + 1, c - b + 1, d - c + 1] = -2 * np.log1p(-squared / 2)
    return table


def hidden_score(light, table):
    steps = np.diff(light, axis=1) + 1
    return table[light[:, :-3], steps[:, :-2], steps[:, 1:-1], steps[:, 2:]]


def donor_photon_score(rows, row_order, table):
    """Worst monitored and hidden-jitter 256-read scores inside a single scan."""
    minimum = np.full(2, np.inf)
    for start in range(1, WIDTH - STRIP - 1, 128):
        stop = min(start + 128, WIDTH - STRIP - 1)
        # Include the neighboring positions for both hypotheses and shifts.
        neighborhood = rows[:, start - 1 : stop + STRIP + 1]
        sums = np.pad(np.cumsum(neighborhood, axis=1, dtype=np.int16),
                      ((0, 0), (1, 0)))
        light = sums[:, STRIP:] - sums[:, :-STRIP]
        scores = photon_separation(light[:, :-1], light[:, 1:])
        per_read = np.minimum(np.minimum(scores[:, :-2], scores[:, 1:-1]), scores[:, 2:])
        for i, values in enumerate((per_read, hidden_score(light, table))):
            cumulative = np.pad(np.cumsum(values[row_order], axis=0), ((1, 0), (0, 0)))
            minimum[i] = min(minimum[i], (cumulative[256:] - cumulative[:-256]).min())
    return minimum


def cyclic_photon_score(mask, table):
    prefix = np.r_[0, np.cumsum(np.r_[mask, mask[:STRIP - 1]], dtype=np.int32)]
    light = prefix[STRIP:] - prefix[:-STRIP]
    scores = photon_separation(light, np.roll(light, -1))
    robust = np.minimum(np.minimum(np.roll(scores, 1), scores), np.roll(scores, -1))
    periodic = np.r_[light[-1:], light, light[:2]][None, :]
    hidden = hidden_score(periodic, table)[0]
    return [float(np.convolve(np.r_[v, v[:255]], np.ones(256), "valid").min())
            for v in (robust, hidden)]


def donor_counts(table):
    path = Path.home() / "butson_towers/artifacts/hadamard-7572/h7572.npz"
    with np.load(path) as data:
        bits = np.unpackbits(data["negative_entry_bits"], axis=1,
                             bitorder=str(data["bitorder"]), count=WIDTH + 1)
    core = bits[1:, 1:] ^ bits[:1, 1:] ^ bits[1:, :1] ^ bits[0, 0]
    assert np.all(core.sum(axis=1) == 3786)
    # Translating the strip by one changes the brightness at its two ends.
    diff = core ^ np.roll(core, -STRIP, axis=1)
    robust = np.roll(diff, 1, axis=1) & diff & np.roll(diff, -1, axis=1)
    for stride in (1, STRIDE):
        rows = stride * np.arange(WIDTH) % WIDTH
        scores = np.full((2, len(WINDOWS)), WIDTH)
        interior = np.full(len(WINDOWS), WIDTH)
        for col in range(0, WIDTH, 128):
            columns = slice(col, col + 128)
            for i, comparisons in enumerate((diff, robust)):
                scores[i] = np.minimum(scores[i], minimum_windows(comparisons[rows, columns]))
            lo, hi = max(col, 1), min(col + 128, WIDTH - STRIP - 1)
            if lo < hi:
                values = minimum_windows(robust[rows, lo:hi], wrap=False)
                interior = np.minimum(interior, values)
        print("donor row stride", stride, "registered, jitter", scores.tolist())
        print("interior strip, single scan, jitter", interior.tolist())
        print("interior Poisson scores, 256 exposures", donor_photon_score(core, rows, table))


def cyclic_counts(table):
    rng = np.random.Generator(np.random.PCG64(7571))
    mask = np.zeros(WIDTH, dtype=np.uint8)
    mask[rng.permutation(WIDTH)[:3786]] = 1
    scores = np.full((2, len(WINDOWS)), WIDTH)
    largest_correlation = 0
    for offset in range(1, WIDTH // 2 + 1):
        diff = mask ^ np.roll(mask, -offset)
        robust = np.roll(diff, 1) & diff & np.roll(diff, -1)
        pair_scores = np.array([minimum_windows(diff), minimum_windows(robust)])
        largest_correlation = max(largest_correlation, abs(WIDTH - 2 * int(diff.sum())))
        scores = np.minimum(scores, pair_scores)
        if offset == STRIP:
            print("cyclic strip", offset, "registered, jitter", pair_scores.tolist())
            # A starting phase is c+t. For each m here, c=1..WIDTH-STRIP-2
            # and t=0..WIDTH-m together realize every phase modulo WIDTH.
            assert WIDTH - STRIP - 2 + WIDTH - max(WINDOWS) >= WIDTH
            print("interior strip, single scan, jitter", pair_scores[1].tolist())
    print("cyclic all separations, registered, jitter", scores.tolist())
    print("max absolute cyclic sign correlation", largest_correlation)
    print("interior Poisson scores, 256 exposures", cyclic_photon_score(mask, table))


if __name__ == "__main__":
    table = hidden_jitter_table()
    donor_counts(table)
    cyclic_counts(table)
