"""Compare certified pole records with first-hit controls matched on public data.

Run with python3 score_registered_address_contrasts.py. The target and negative
control are evaluated after recording every grid's full spectrum. For a cell,
the word averages a fixed score equally over its four public Jacobi patterns.
On each grid the centered signal is the pole word minus its public control.
Two independent repetitions give B times the real cross-product of normalized
Fourier coefficients. This estimates repeatable power across fresh setups and
can be negative on a finite sample. The comparison uses the same calculation
on two public controls. Grids have equal weight and each input contributes one
observation to a standard error. Entries from a shared pool are dependent.
"""

import argparse
from collections import Counter
from math import gcd, sqrt
from random import Random

import numpy as np

from collect_registered_grid_readings import collect, jacobi


# Disjoint prime pairs sampled in [2^29, 2^30) with the existing public
# benchmark's prime_pairs(12, 20261206). The generator receives only N.
MODULI = (
    789614281439143471, 572513211870460337, 340335032683651517,
    716403131792965063, 376755904057050743, 637222763119395133,
    586229959290378751, 590150029688979239, 739754962966408001,
    495785093458469797, 898238415082412771, 892897063354812713,
)
GRIDS = (5, 7, 11, 13, 17)
SCORES = ("Jacobi(T^(N-1)-1)", "Jacobi(T^N+T+1)", "sign([R+2]-[2-T])")
PATTERNS = ((1, 1), (1, -1), (-1, 1), (-1, -1))


def public_table(n, rng, cap):
    """Uniform proposals, legal T only, repeating the shared first-hit design."""
    entries = {}
    target = 4 * sum(GRIDS)
    inv_two = (n + 1) // 2
    for trials in range(1, cap + 1):
        t = rng.randrange(n)
        divisors = [gcd(t - i, n) for i in (0, 1, 2)]
        if any(1 < d < n for d in divisors):
            return {}, trials, 'factor'
        if n in divisors:
            continue
        signs = jacobi(t * inv_two % n, n), jacobi(t - 1, n)
        for b in GRIDS:
            entries.setdefault((b, t % b, signs), t)
        if len(entries) == target:
            return entries, trials, 'complete'
    return {}, cap, 'timeout'


def address_scores(t, n, counts):
    # The same full address may fill several grids. Ties, zeros and proper
    # factors here are counted once per distinct address in the given table.
    u = pow(t, n - 1, n)
    values = ((u - 1) % n, (t * u + t + 1) % n)
    scores = []
    for i, v in enumerate(values):
        d = gcd(v, n)
        if d != 1:
            counts[f'feature_{i + 1}_zeros'] += 1
            if d < n:
                counts[f'feature_{i + 1}_proper_gcds'] += 1
        scores.append(jacobi(v, n))
    w = (2 - t) % n
    s = 2 * pow(w, -1, n) % n
    counts['address_ties'] += s == w
    counts['distinct_addresses_scored'] += 1
    return scores + [int(s > w) - int(s < w)]


def cell_words(entries, n, counts):
    values = {t: address_scores(t, n, counts) for t in sorted(set(entries.values()))}
    return {b: np.asarray([[values[entries[b, v, bits]] for bits in PATTERNS]
                           for v in range(b)]).mean(axis=1).T for b in GRIDS}


def repetition(n, rngs, cap, counts):
    pool = collect(n, GRIDS, raw_cap=cap, setup_draw_cap=20_000,
                   certified_positive_only=True, rng=rngs[0])
    counts['raw_trials'] += pool.trials
    counts['setup_draws'] += pool.setup_draws
    counts['native_' + pool.status] += 1
    if pool.status != 'complete':
        return None
    entries = {(b, v, (bits[1], bits[3])): pool.rows[row].t
               for (b, v, bits), row in pool.entries.items()}
    tables = [cell_words(entries, n, counts)]
    for rng in rngs[1:]:
        entries, draws, status = public_table(n, rng, cap)
        counts['control_draws'] += draws
        counts['control_' + status] += 1
        if status != 'complete':
            return None
        tables.append(cell_words(entries, n, counts))
    pole, control, independent_control = tables
    differences = {}
    means = []
    for b in GRIDS:
        words = np.stack((pole[b] - control[b], independent_control[b] - control[b]))
        means.append(words.mean(axis=-1))
        words -= words.mean(axis=-1, keepdims=True)
        differences[b] = np.fft.fft(words, axis=-1) / b
    return differences, np.mean(means, axis=0)


def collect_spectra(n, seed, cap, counts):
    rng = Random(seed)
    streams = [[Random(rng.getrandbits(128)) for _ in range(3)] for _ in range(2)]
    first = repetition(n, streams[0], cap, counts)
    if first is None:
        return None
    second = repetition(n, streams[1], cap, counts)
    if second is None:
        return None
    powers = {b: b * (first[0][b] * second[0][b].conjugate()).real for b in GRIDS}
    return powers, (first[1] + second[1]) / 2


def retrospective_score(n, powers):
    # One held-out 1+p+q per modulus in MODULI order. This function is called
    # only after generation and construction of all public spectral bins.
    targets = (1781630729, 1554169423, 1167942883, 1728773985,
               1235831905, 1600155107, 1599920849, 1622646721,
               1721178751, 1412464103, 1896957301, 1897279447)
    f = targets[MODULI.index(n)]
    scores = []
    for b in GRIDS:
        # The odd carrier moves 1+p+q on the doubled grid to (1+p+q-B)/2.
        target = (f - b) // 2 % b
        compatible = [(1 + x + (n % b) * pow(x, -1, b)) * ((b + 1)//2) % b
                      for x in range(1, b)]
        assert target in compatible
        scores.append(np.stack((powers[b][:, :, target],
                                powers[b][:, :, compatible].mean(axis=-1)), axis=-1))
    return np.mean(scores, axis=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=int, default=len(MODULI))
    parser.add_argument('--seed', type=int, default=20261206)
    parser.add_argument('--cap', type=int, default=20_000)
    args = parser.parse_args()
    if not 2 <= args.inputs <= len(MODULI) or not 1 <= args.cap <= 100_000:
        parser.error('require 2..12 inputs and 1..100000 proposals per pool')
    counts = Counter({key: 0 for key in (
        'native_factor', 'control_factor', 'feature_1_zeros', 'feature_2_zeros',
        'feature_1_proper_gcds', 'feature_2_proper_gcds', 'address_ties')})
    master = Random(args.seed)
    results = {}
    for n in MODULI[:args.inputs]:
        outcome = collect_spectra(n, master.getrandbits(128), args.cap, counts)
        if outcome is not None:
            results[n] = outcome
    print(f'seed={args.seed} grids={GRIDS} complete_inputs={len(results)}/{args.inputs} '
          f'proposal_cap={args.cap} setup_draw_cap=20000; no replacement inputs or retries')
    print(dict(sorted(counts.items())))
    if len(results) < 2:
        print('Insufficient complete inputs to estimate dispersion.')
        return
    scores = np.asarray([retrospective_score(n, outcome[0]) for n, outcome in results.items()])
    means = np.asarray([outcome[1] for outcome in results.values()])
    print('score                   target    compatible  enrichment   SE(enrich) '
          'control-enrich  SE(control)   mean-gap    SE(mean)')
    def standard_error(observations):
        return observations.std(ddof=1) / sqrt(len(observations))

    for i, label in enumerate(SCORES):
        target, reference = scores[:, 0, i, :].T
        diff = target - reference
        blank = scores[:, 1, i, 0] - scores[:, 1, i, 1]
        gap = means[:, 0, i]
        print(f'{label:23} {target.mean():9.5f} {reference.mean():10.5f} '
              f'{diff.mean():10.5f} {standard_error(diff):11.5f} {blank.mean():13.5f} '
              f'{standard_error(blank):12.5f} {gap.mean():10.5f} {standard_error(gap):11.5f}')


if __name__ == '__main__':
    main()
