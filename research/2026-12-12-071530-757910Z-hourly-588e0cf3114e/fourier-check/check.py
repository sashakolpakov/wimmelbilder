"""Finite exhaustive Fourier check and specified Gaussian fiber comparisons."""
import itertools
import json
import math
from pathlib import Path

import numpy as np
from flint import fmpz

ODD_PRIMES = [3, 5, 7, 11, 13]
PERIOD = 8 * math.prod(ODD_PRIMES)
FREQUENCIES = np.arange(PERIOD, dtype=np.int64)


def valuation(n, prime):
    count = 0
    while n % prime == 0:
        n //= prime
        count += 1
    return count


def local_fourier(prime, exponent):
    if exponent == 0:
        values = np.zeros(prime, dtype=complex)
        values[0] = 1
        return values
    if exponent % 2 == 0:
        values = np.full(prime, -1 / prime, dtype=complex)
        values[0] += 1
        return values
    gauss = 1 if prime % 4 == 1 else 1j
    return np.array([int(fmpz(-j).jacobi(prime)) for j in range(prime)]) * (gauss / math.sqrt(prime))


def chinese_frequency(k, modulus):
    return k * pow(PERIOD // modulus, -1, modulus) % modulus


def archimedean_gaussian(frequency, center, width):
    # Only for the direct finite test, not the asymptotic evaluator.
    labels = np.arange(math.floor(center - 10 * width), math.ceil(center + 10 * width) + 1)
    weight = np.exp(-np.pi * ((labels - center) / width) ** 2)
    return np.sum(weight * np.exp(2j * np.pi * frequency * labels))


def test(rows):
    local_exponents = [[valuation(row, p) for p in ODD_PRIMES] for row in rows]
    private = []
    for i, row in enumerate(rows):
        primes = [p for j, p in enumerate(ODD_PRIMES)
                  if local_exponents[i][j] == 1 and local_exponents[1 - i][j] == 0]
        assert len(primes) >= 2
        private.append(primes[:2])
    # Independent physical reference for both rows at every odd label.
    odd = np.arange(1, PERIOD, 2)
    direct_sign = [np.fromiter((int(fmpz(row).jacobi(int(n))) for n in odd),
                               dtype=np.int8, count=len(odd)) for row in rows]
    proposals = []
    for subset in itertools.product((0, 1), repeat=2):
        factors = [h for h, included in zip(rows, subset) if included]
        table8 = np.zeros(8, dtype=float)
        for unit in (1, 3, 5, 7):
            chi = 1
            for h in factors:
                v = valuation(h, 2)
                u = h // (2 ** v)
                chi *= int(fmpz(2).jacobi(unit)) ** v
                chi *= (-1) ** (((u - 1) // 2) * ((unit - 1) // 2))
            table8[unit] = chi
        gauss8 = np.fft.fft(table8) / 8
        section = gauss8[chinese_frequency(FREQUENCIES, 8)]
        for j, prime in enumerate(ODD_PRIMES):
            exponent = sum(e[j] for e, include in zip(local_exponents, subset) if include)
            section *= local_fourier(prime, exponent)[chinese_frequency(FREQUENCIES, prime)]
        prediction = np.ones(PERIOD, dtype=bool)
        for chosen, primes in zip(subset, private):
            for p in primes:
                prediction &= (FREQUENCIES % p != 0) == bool(chosen)
        assert not np.any(np.abs(section[~prediction]) > 1e-14)
        proposals.append((subset, prediction, section))

    results = []
    for signs in itertools.product((-1, 1), repeat=2):
        weight = np.zeros(PERIOD)
        weight[odd] = (1 + signs[0] * direct_sign[0]) * (1 + signs[1] * direct_sign[1]) / 4
        direct = np.fft.fft(weight) / PERIOD
        predicted = np.zeros(PERIOD, dtype=complex)
        for subset, address, section in proposals:
            scalar = math.prod(s for s, flag in zip(signs, subset) if flag) / 4
            predicted[address] = scalar * section[address]
        coefficient_error = float(np.max(np.abs(direct - predicted)))
        power_error = abs(float(np.sum(np.abs(predicted) ** 2)) - float(np.mean(weight ** 2)))
        assert coefficient_error < 1e-10 and power_error < 1e-10
        # Select a reference address inside each nonempty constituent, plus two unreachable addresses.
        ell = private[0][0]
        rest = PERIOD // ell
        addresses = {0, 1}
        for subset, _, section in proposals:
            eligible = np.flatnonzero(np.abs(section) > 1e-10)
            for k in (eligible[0], eligible[len(eligible) // 2]):
                addresses.add(int(k) * pow(ell, -1, rest) % rest)
        errors = []
        for h, width in itertools.product(sorted(addresses), (2.75, 9.5)):
            center = 13.25
            beta = h / rest
            indices = (h * ell + np.arange(ell) * rest) % PERIOD
            left = sum(direct[int(k)] * archimedean_gaussian(beta + j / ell, center, width)
                       for j, k in enumerate(indices))
            primitive = bool(indices[0] % private[0][1])
            local = local_fourier(ell, int(primitive))
            # Pick a nonzero local coefficient to extract the independent other-coordinate product.
            j0 = 1 if primitive else 0
            factor = predicted[int(indices[j0])] / local[j0]
            right = 0j
            for m in range(math.floor(ell * (beta - 10 / width)), math.ceil(ell * (beta + 10 / width)) + 1):
                gap = beta - m / ell
                right += local[-m % ell] * math.exp(-np.pi * (width * gap) ** 2) * np.exp(2j * np.pi * center * gap)
            errors.append(float(abs(left - width * factor * right)))
        assert max(errors) < 1e-10
        results.append(dict(signs=signs, maximum_coefficient_error=coefficient_error,
                            parseval_error=power_error, gaussian_fibers=len(errors), maximum_fiber_error=max(errors)))
    return dict(rows=rows, private=private, period=PERIOD, results=results)


if __name__ == "__main__":
    data = [test(rows) for rows in ((105, 1001), (630, 429))]
    print(json.dumps(data, indent=2))
