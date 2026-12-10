#!/usr/bin/env python3
"""Probe quadratic modular phases without gcd in signal generation."""
import argparse
import json
import math
import time
import numpy as np
from distributed_gcd_sampling import prime


def prime_weights(length):
    is_prime = np.ones(length, dtype=bool)
    is_prime[:2] = False
    for k in range(2, math.isqrt(length - 1) + 1):
        if is_prime[k]:
            is_prime[k*k:length:k] = False
    weights = np.zeros(length, dtype=np.float64)
    positions = np.flatnonzero(is_prime)
    weights[positions] = np.log(positions)
    return weights


def analyze(p, q, length, top=100, mode='quadratic', seed=42):
    if not prime(p) or not prime(q) or p == q:
        raise ValueError('p and q must be distinct primes')
    n = p * q
    # x*x uses signed int64, so require x <= sqrt(INT64_MAX).
    if n > np.iinfo(np.int64).max or length < 2 or length > min(n, 2_000_000) or top < 1:
        raise ValueError('require signed-64-bit N, 2 <= length <= min(N, 2000000), top >= 1')
    if mode not in ('quadratic', 'linear', 'random', 'prime_quadratic', 'shuffled_quadratic'):
        raise ValueError('unknown mode')
    start = time.perf_counter()
    x = np.arange(length, dtype=np.int64)
    if mode in ('quadratic', 'prime_quadratic', 'shuffled_quadratic'):
        residues = (x*x) % n
    elif mode == 'linear':
        residues = x % n
    else:
        residues = np.random.default_rng(seed).integers(0, n, size=length, dtype=np.int64)
    signal = np.exp((2j * np.pi / n) * residues)
    if mode in ('prime_quadratic', 'shuffled_quadratic'):
        weights = prime_weights(length)
        if mode == 'shuffled_quadratic':
            weights = np.random.default_rng(seed).permutation(weights)
        signal *= weights
    signal_seconds = time.perf_counter() - start
    start = time.perf_counter()
    spectrum = np.abs(np.fft.fft(signal))
    fft_seconds = time.perf_counter() - start
    # Positive frequencies only, no zero-frequency component; symmetric ranges
    # give periods >= 2. A complex signal need not have symmetric magnitudes.
    bins = np.arange(1, length // 2 + 1)
    ordered = bins[np.argsort(-spectrum[bins], kind='stable')]
    peaks = []
    checks = 0
    for k in ordered[:top]:
        period = length / int(k)
        candidates = sorted(set((math.floor(period), math.ceil(period))))
        factors = []
        for candidate in candidates:
            if 1 < candidate < n:
                checks += 1
                if n % candidate == 0:
                    factors.append(candidate)
        peaks.append({'bin': int(k), 'amplitude': float(spectrum[k]),
                      'period_estimate': period, 'verified_factors': factors})
    diagnostics = []
    for factor in (p, q):
        k = round(length / factor)
        rank = int(np.flatnonzero(ordered == k)[0] + 1) if 1 <= k <= length // 2 else None
        diagnostics.append({'factor': factor, 'nearest_bin': k, 'rank': rank,
                            'amplitude': float(spectrum[k]) if rank else None})
    return {'N': n, 'p': p, 'q': q, 'mode': mode, 'length': length, 'top': top,
            'signal_seconds': signal_seconds, 'fft_seconds': fft_seconds,
            'candidate_divisibility_checks': checks, 'peaks': peaks,
            'oracle_fundamentals': diagnostics}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--p', type=int, default=101)
    parser.add_argument('--q', type=int, default=113)
    parser.add_argument('--lengths', nargs='+', type=int, default=[64, 256, 1024, 4096, 11413])
    parser.add_argument('--top', type=int, default=100)
    parser.add_argument('--seed', type=int, default=42)
    args = parser.parse_args()
    try:
        result = [analyze(args.p, args.q, length, args.top, mode, args.seed)
                  for length in args.lengths for mode in ('quadratic', 'linear', 'random',
                                                          'prime_quadratic', 'shuffled_quadratic')]
    except (ValueError, OverflowError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
