#!/usr/bin/env python3
"""Experimental Fourier analysis on a uniformly spaced prime-index axis."""
import argparse
import json
import math
import time
import numpy as np
from distributed_gcd_sampling import prime


def analyze(p, q, length, top=40, mode='ordered', seed=42):
    if not prime(p) or not prime(q) or p == q:
        raise ValueError('distinct prime factors required')
    n = p*q
    if n > 2_000_000 or n < 5 or length < 2 or top < 1:
        raise ValueError('require N <= 2000000, length >= 2, and top >= 1')
    if mode not in ('ordered', 'shuffled'):
        raise ValueError('invalid mode')
    total_start = time.perf_counter()
    limit = min(n - 1, max(16, 2 * length))
    while True:
        is_prime = np.ones(limit + 1, dtype=bool)
        is_prime[:2] = False
        for k in range(2, math.isqrt(limit) + 1):
            if is_prime[k]:
                is_prime[k*k:limit+1:k] = False
        primes = np.flatnonzero(is_prime).astype(np.int64)
        if length <= len(primes):
            break
        if limit == n - 1:
            raise ValueError('length exceeds the number of primes below N')
        limit = min(n - 1, 2 * limit)
    # The prime lookup table is public; factors appear in it but are not labelled.
    positions = primes[:length]
    sequence = positions if mode == 'ordered' else np.random.default_rng(seed).permutation(positions)
    residues = (sequence * sequence) % n
    signal = np.exp(2j * np.pi * residues / n)
    amplitudes = np.abs(np.fft.fft(signal))
    bins = np.arange(1, length//2 + 1)
    ordered = bins[np.argsort(-amplitudes[bins], kind='stable')]
    peaks = []
    checks = 0
    for k in ordered[:top]:
        period = length / int(k)
        indexes = sorted(set((math.floor(period), math.ceil(period))))
        candidates = [int(primes[i-1]) for i in indexes if 1 <= i <= len(primes)]
        verified = []
        for candidate in candidates:
            checks += 1
            if candidate < n and n % candidate == 0:
                verified.append(candidate)
        peaks.append({'bin': int(k), 'amplitude': float(amplitudes[k]),
                      'prime_index_period': period, 'candidate_primes': candidates,
                      'verified_factors': verified})
    return {'N': n, 'p': p, 'q': q, 'mode': mode, 'length': length, 'seed': seed,
            'prime_sieve_limit': limit, 'candidate_checks': checks,
            'elapsed_seconds_including_sieve_fft_sort_checks': time.perf_counter()-total_start,
            'peaks': peaks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--p', type=int, default=101)
    parser.add_argument('--q', type=int, default=113)
    parser.add_argument('--length', type=int, default=512)
    parser.add_argument('--top', type=int, default=40)
    parser.add_argument('--seed', type=int, default=42)
    args = parser.parse_args()
    try:
        results = [analyze(args.p, args.q, args.length, args.top, mode, args.seed) for mode in ('ordered', 'shuffled')]
    except (ValueError, OverflowError) as exc:
        parser.error(str(exc))
    print(json.dumps(results, indent=2))


if __name__ == '__main__':
    main()
