#!/usr/bin/env python3
"""Finite gcd-signal spectrum: diagnostic experiment, not a factoring method."""
import argparse
import json
import math
import time

import numpy as np
from distributed_gcd_sampling import prime


def analyze(p, q, length, top=20):
    if not prime(p) or not prime(q) or p == q:
        raise ValueError('p and q must be distinct primes')
    n = p * q
    if n > np.iinfo(np.int64).max:
        raise ValueError('N must fit in signed 64-bit integers')
    if not 2 <= length <= min(n, 5_000_000) or top < 1:
        raise ValueError('length must be 2..min(N, 5000000), and top must be positive')
    start = time.perf_counter()
    x = np.arange(1, length + 1, dtype=np.int64)
    divisors = np.gcd(x, n)
    signal = ((divisors > 1) & (divisors < n)).astype(np.float64)
    signal_seconds = time.perf_counter() - start
    start = time.perf_counter()
    spectrum = np.abs(np.fft.rfft(signal))
    fft_seconds = time.perf_counter() - start
    # Remove the constant component; rank all nonzero bins, ties ordered by index.
    bins = np.arange(1, len(spectrum))
    ordered = bins[np.argsort(-spectrum[1:], kind='stable')]
    hits = int(signal.sum())
    peaks = []
    for k in ordered[:top] if hits else []:
        period = length / int(k)
        candidates = sorted(set((math.floor(period), math.ceil(period))))
        factors = [v for v in candidates if 1 < v < n and n % v == 0]
        peaks.append({'bin': int(k), 'frequency': int(k) / length,
                      'amplitude': float(spectrum[k]), 'period_estimate': period,
                      'verified_factors_from_floor_or_ceil': factors})
    oracle = []
    for factor in (p, q):
        k = round(length / factor)
        rank = int(np.flatnonzero(ordered == k)[0] + 1) if hits and 1 <= k < len(spectrum) else None
        oracle.append({'factor': factor, 'expected_bin': k, 'rank': rank,
                       'amplitude': float(spectrum[k]) if rank is not None else None})
    return {'N': n, 'p': p, 'q': q, 'length': length, 'samples': length,
            'nontrivial_gcd_hits': hits, 'signal_seconds': signal_seconds,
            'fft_seconds': fft_seconds, 'top_peaks': peaks,
            'oracle_fundamentals': oracle,
            'note': 'Factors in oracle_fundamentals are known inputs for evaluation only.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--p', type=int, default=101)
    parser.add_argument('--q', type=int, default=113)
    parser.add_argument('--lengths', type=int, nargs='+', default=[64, 256, 1024, 4096, 11413])
    parser.add_argument('--top', type=int, default=10)
    args = parser.parse_args()
    try:
        results = [analyze(args.p, args.q, n, args.top) for n in args.lengths]
    except (ValueError, OverflowError) as exc:
        parser.error(str(exc))
    print(json.dumps(results, indent=2))


if __name__ == '__main__':
    main()
