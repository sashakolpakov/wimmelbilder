#!/usr/bin/env python3
"""Reproducible distributed-sampling baseline, not a factoring speedup."""
import argparse
import json
import math
import random
from concurrent.futures import ProcessPoolExecutor


def prime(n):
    if n <  2:
        return False
    return all(n % d for d in range(2, math.isqrt(n) + 1))


def sample_group(args):
    p, q, samples, seed, worker = args
    n = p * q
    rng = random.Random(f'{seed}:{worker}')
    counts = {str(p): 0, str(q): 0}
    for _ in range(samples):
        g = math.gcd(rng.randrange(1, n), n)
        if 1 < g < n:
            counts[str(g)] += 1
    return {'worker': worker, 'samples': samples, 'factor_hits': counts}


def run(p, q, workers, samples, seed, processes=1):
    if not prime(p) or not prime(q) or p == q:
        raise ValueError('p and q must be distinct primes')
    if workers < 1 or samples < 1 or processes < 1:
        raise ValueError('workers, samples and processes must be positive')
    n = p * q
    tasks = [(p, q, samples, seed, worker) for worker in range(workers)]
    if processes == 1:
        groups = list(map(sample_group, tasks))
    else:
        with ProcessPoolExecutor(max_workers=min(processes, workers)) as pool:
            groups = list(pool.map(sample_group, tasks))
    total = workers * samples
    hits = sum(sum(g['factor_hits'].values()) for g in groups)
    probability = (p + q - 2) / (n - 1)
    return {'N': n, 'p': p, 'q': q, 'seed': seed, 'groups': groups,
            'total_samples': total, 'hits': hits, 'observed_rate': hits / total,
            'theoretical_rate': probability, 'expected_hits': total * probability,
            'probability_at_least_one': -math.expm1(total * math.log1p(-probability))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--p', type=int, default=101)
    parser.add_argument('--q', type=int, default=113)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--samples-per-worker', type=int, default=10000)
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--processes', type=int, default=1,
                        help='CPU processes (default: 1)')
    args = parser.parse_args()
    try:
        result = run(args.p, args.q, args.workers, args.samples_per_worker, args.seed, args.processes)
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
