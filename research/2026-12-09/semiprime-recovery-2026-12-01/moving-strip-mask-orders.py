"""Compare two physical sequences of the same mask on a moving bright strip."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path.home() / "nanoeye"))
from masks import H7572


EXPOSURES = 24
STRIP_WIDTH = 64
PHOTONS_PER_EXPOSURE = 6400
TRIALS = 4096
SEED = 20261205


def observation_model(rows):
    width = rows.shape[1]
    index = np.arange(width)
    signal = np.empty((EXPOSURES, width), dtype=np.int16)
    for t, row in enumerate(rows):
        extended = np.r_[row, row[: STRIP_WIDTH - 1]]
        prefix = np.r_[0, np.cumsum(extended)]
        window = prefix[STRIP_WIDTH:] - prefix[:-STRIP_WIDTH]
        signal[t] = window[(index + t) % width]
    # Conditional on the total detected photons, their channel assignments
    # are binomial. The possible indices are distinct signed strip sums.
    p_on = (np.arange(-STRIP_WIDTH, STRIP_WIDTH + 1, 2) + STRIP_WIDTH) / (2 * STRIP_WIDTH)
    cell = (signal + STRIP_WIDTH) // 2
    mixture_types = []
    for levels in cell:
        triplets = np.stack([np.roll(levels, 1), levels, np.roll(levels, -1)], axis=1)
        mixture_types.append(np.unique(triplets, axis=0, return_inverse=True))
    return cell, p_on, mixture_types


def classify(rows, starts, offsets, lost, totals, rng):
    width = rows.shape[1]
    cell, p_on, mixture_types = observation_model(rows)
    counts = np.empty_like(totals)
    for t in range(EXPOSURES):
        levels = cell[t, (starts + offsets[:, t]) % width]
        counts[:, t] = rng.binomial(totals[:, t], p_on[levels])

    # Only interior probabilities occur for either mask prefix here.
    used = np.unique(cell)
    assert np.all((p_on[used] > 0) & (p_on[used] < 1))
    log_on = np.zeros_like(p_on)
    log_off = np.zeros_like(p_on)
    log_on[used] = np.log(p_on[used])
    log_off[used] = np.log1p(-p_on[used])
    estimates = np.empty_like(starts)
    for lo in range(0, len(starts), 32):
        batch = slice(lo, lo + 32)
        scores = np.zeros((len(starts[batch]), width))
        for t, (triplets, position_type) in enumerate(mixture_types):
            bright = counts[batch, t, None]
            dark = totals[batch, t, None] - bright
            terms = bright * log_on + dark * log_off
            left, mid, right = triplets.T
            neighbors = np.logaddexp(terms[:, left], terms[:, right]) + np.log(0.1)
            log_probability = np.logaddexp(neighbors, terms[:, mid] + np.log(0.8))
            log_probability[lost[batch] == t] = 0
            scores += log_probability[:, position_type]
        estimates[batch] = np.argmax(scores, axis=1)
    error = np.abs(estimates - starts)
    return np.minimum(error, width - error)


def main():
    mask = H7572()
    rng, published_noise, interleaved_noise, designs, shuffled_noise, random_noise = [
        np.random.default_rng(seed) for seed in np.random.SeedSequence(SEED).spawn(6)
    ]
    starts = rng.integers(mask.width, size=TRIALS)
    offsets = rng.choice([-1, 0, 1], size=(TRIALS, EXPOSURES), p=[0.1, 0.8, 0.1])
    lost = rng.integers(EXPOSURES, size=TRIALS)
    totals = rng.poisson(PHOTONS_PER_EXPOSURE, size=(TRIALS, EXPOSURES))
    t = np.arange(EXPOSURES)
    shuffled = designs.choice(mask.width, size=EXPOSURES, replace=False)
    balanced = np.repeat(np.array([-1, 1], dtype=np.int8), mask.width // 2)
    random_rows = np.stack([designs.permutation(balanced) for _ in t])
    schedules = [
        ("published", mask.rows(t), published_noise),
        ("interleaved", mask.rows(631 * (t % 12) + t // 12), interleaved_noise),
        ("shuffled H7572", mask.rows(shuffled), shuffled_noise),
        ("random balanced masks", random_rows, random_noise),
    ]
    for label, rows, noise in schedules:
        error = classify(rows, starts, offsets, lost, totals, noise)
        print(label, "exact", int(np.sum(error == 0)), "within 1 pixel",
              int(np.sum(error <= 1)), "out of", TRIALS)


if __name__ == "__main__":
    main()
