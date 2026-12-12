"""Independent floating-point checks of sharp Cartesian Jacobi packets."""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np


BLOCKS = (33, 5, 29, 49, 53, 101)
FACTORS = ((3, 11), (5,), (29,), (7, 7), (53,), (101,))
ROWS = (BLOCKS[:3], BLOCKS[3:])
PERIOD = math.prod(BLOCKS)
INTERVALS = ((1, 15), (23, 35), (10000013, 10000025), (8, 8))
PACKETS = {
    "dc": (0, (0, 0, 0, 0, 0, 0)),
    "both-forced-singleton": (0, (1, 2, 7, 7, 5, 8)),
    "incompatible-singleton": (0, (1, 0, 7, 7, 5, 8)),
    "wrapped-optional": (1, (-1, 1, -1, 0, -1, 1)),
    "mixed": (1, (32, 4, 28, 7, 52, 3)),
    "two-forced": (1, (1, 3, 7, 7, 5, 8)),
    "wide": (2, (0, 1, 28, 7, 52, 16)),
    "imprimitive-zero": (1, (0, 1, 28, 3, 5, 8)),
}


def jacobi(a, n):
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        if a % 4 == n % 4 == 3:
            result = -result
        a, n = n % a, a
    return result if n == 1 else 0


def phase(numerator, denominator):
    return np.exp((2j * np.pi / denominator) * (numerator % denominator))


def gauss_coefficient(index, k):
    m = BLOCKS[index]
    coeff = 1.0 + 0j
    for p in sorted(set(FACTORS[index])):
        exponent = FACTORS[index].count(p)
        pe = p**exponent
        q, repeat = m // pe, pe // p
        freq = (k * pow(q, -1, pe)) % pe
        if freq % repeat:
            return 0j
        reduced = freq // repeat
        if not exponent % 2:
            coeff *= 1 - 1 / p if reduced == 0 else -1 / p
        elif reduced:
            legendre = jacobi(-reduced, p)
            coeff *= legendre * (1 if p % 4 == 1 else 1j) / math.sqrt(p)
        else:
            return 0j
    return coeff


LOCAL = [np.array([gauss_coefficient(i, k) for k in range(m)])
         for i, m in enumerate(BLOCKS)]


def direct_row_transforms():
    """Physical row Jacobi evaluation, without prime factorization, then FFT."""
    local_error = 0.0
    for i, m in enumerate(BLOCKS):
        physical = np.fromiter((jacobi(x, m) for x in range(m)), float)
        local_error = max(local_error, np.max(abs(np.fft.fft(physical) / m - LOCAL[i])))
    tables = {}
    row_error = 0.0
    for r, row in enumerate(ROWS):
        n = math.prod(row)
        x = np.arange(n, dtype=np.int64)
        character = np.fromiter((jacobi(v, n) for v in range(n)), float)
        prediction = np.ones(n, dtype=complex)
        for j, m in enumerate(row):
            lookup = (x * pow(n // m, -1, m)) % m
            prediction *= LOCAL[3*r+j][lookup]
        for target in (-1, 1):
            table = np.fft.fft((1 + target * character) / 2) / n
            tables[r, target] = table
            theory = target * prediction / 2
            theory[0] += 0.5
            row_error = max(row_error, np.max(abs(table - theory)))
    return tables, float(local_error), float(row_error)


def weight(index, offset, marked):
    if not marked:
        return 1
    return 1j**((offset*offset + (index+1)*offset + index) % 4)


def signed_center(c, m):
    return (c + m//2) % m - m//2


def reference(tables, centers, F, marked, signs, left, right):
    """Enumerate every Fourier address and apply projected physical row FFTs."""
    ks, vals = [], []
    for r, row in enumerate(ROWS):
        n = math.prod(row)
        local_keys, local_values = [], []
        for offsets in itertools.product(range(-F, F+1), repeat=3):
            k = sum((centers[3*r+j]+v) * (n//m)
                    for j, (v, m) in enumerate(zip(offsets, row))) % n
            mark = math.prod(weight(3*r+j, v, marked) for j, v in enumerate(offsets))
            local_keys.append(k)
            local_values.append(tables[r, signs[r]][k] * mark)
        ks.append(np.array(local_keys, dtype=np.int64) * (PERIOD//n))
        vals.append(np.array(local_values))
    k = (ks[0][:, None] + ks[1]) % PERIOD
    v = vals[0][:, None] * vals[1]
    result = 0j
    for x in range(left | 1, right+1, 2):
        result += np.sum(v * phase(k * x, PERIOD))
    return result


def demodulated_data(centers, F, marked):
    """Extract the unique carrier from forced rows only."""
    data = []
    carrier = 0
    for r, row in enumerate(ROWS):
        c = [signed_center(centers[3*r+j], m) for j, m in enumerate(row)]
        forced = any(abs(value) > F for value in c)
        block_terms = []
        dc = 0 if forced else 1
        for j, m in enumerate(row):
            i = 3*r+j
            if forced:
                carrier += c[j] * (PERIOD//m)
            else:
                dc *= weight(i, -c[j], marked)
            terms = [(offset if forced else c[j]+offset,
                      weight(i, offset, marked) * LOCAL[i][(c[j]+offset) % m])
                     for offset in range(-F, F+1)]
            block_terms.append((m, terms))
        data.append((dc, block_terms))
    return data, carrier % PERIOD


def product_at(data, frequency, signs, x):
    value = phase(frequency*x, PERIOD)/4
    for (dc, row), target in zip(data, signs):
        value *= dc + target * math.prod(
            sum(coeff * phase(v*x, m) for v, coeff in terms) for m, terms in row)
    return value


@lru_cache(maxsize=None)
def binomials(degree):
    result = np.zeros((degree+1, degree+1))
    for k in range(degree+1):
        result[k,:k+1] = [math.comb(k, j) for j in range(k+1)]
    return result


@lru_cache(maxsize=1024)
def geometric_moments(n, radius, carrier, degree):
    """Centered, scaled power moments of n terms in a geometric progression.

    Absolute positions are 2j-(n-1). Splitting into consecutive halves
    translates their centers by -n_right and +n_left, respectively.
    """
    total = np.zeros(degree+1, dtype=complex)
    if n == 1:
        total[0] = 1
        return total
    left = n // 2
    right = n-left
    k = np.arange(degree+1)
    offsets = k[:, None] - k
    for length, shift in ((left, -right), (right, left)):
        sub = geometric_moments(length, radius, carrier, degree)
        translation = binomials(degree) * (shift/radius)**np.maximum(0, offsets)
        total += phase(carrier*shift, PERIOD) * (translation @ sub)
    return total


@lru_cache(maxsize=None)
def exponential_polynomial(angle):
    """Coefficients and analytic tail bound, for the scaled variable in [-1,1]."""
    A = abs(angle)
    coeff = [1+0j]
    scale = 1.0
    degree = 0
    while True:
        next_bound = scale*A/(degree+1)
        tail = math.exp(A)*next_bound
        if tail <= 1e-20:
            break
        degree += 1
        scale = next_bound
        coeff.append(coeff[-1] * (1j*angle/degree))
    return np.array(coeff), tail


def product_with_error(left, right):
    a, A, e = left
    b, B, f = right
    return np.convolve(a, b), A*B, A*f+B*e+e*f


def taylor_panel(data, carrier, signs, first, n):
    center = first + (n-1)
    radius = max(1, n-1)
    product = np.array([0.25+0j]), 0.25, 0.
    for (dc, row), target in zip(data, signs):
        rp = np.array([1+0j]), 1., 0.
        for m, terms in row:
            poly = np.zeros(1, dtype=complex)
            norm = error = 0.
            for v, coeff in terms:
                if not coeff:
                    continue
                local, rem = exponential_polynomial(2*np.pi*radius*v/m)
                if len(local) > len(poly):
                    poly = np.pad(poly, (0, len(local)-len(poly)))
                poly[:len(local)] += (coeff*phase(v*center, m))*local
                norm += abs(coeff)
                error += abs(coeff) * rem
            rp = product_with_error(rp, (poly, norm, error))
        rpoly = rp[0] * target
        rpoly[0] += dc
        product = product_with_error(product, (rpoly, abs(dc)+rp[1], rp[2]))
    poly, _, error = product
    moments = geometric_moments(n, radius, carrier, len(poly)-1)
    return phase(carrier*center, PERIOD) * np.dot(poly, moments), n*error


def taylor_reading(data, carrier, signs, left, right):
    x = left | 1
    value, error = 0j, 0.
    while x <= right:
        n = min(4, (right-x)//2+1)
        block, bound = taylor_panel(data, carrier, signs, x, n)
        value += block
        error += bound
        x += 2*n
    return value, error


def run():
    tables, le, re = direct_row_transforms()
    stats = defaultdict(dict)
    maximum = defaultdict(float)
    comparisons = 0
    for name, (F, centers) in PACKETS.items():
        for marked, signs, interval in itertools.product((False, True),
                itertools.product((-1,1), repeat=2), INTERVALS):
            data, carrier = demodulated_data(centers, F, marked)
            left, right = interval
            original = reference(tables, centers, F, marked, signs, left, right)
            direct = sum(product_at(data, carrier, signs, x) for x in range(left|1, right+1, 2))
            approx, truncation = taylor_reading(data, carrier, signs, left, right)
            bound = (right-left+1)/4*(1+(2*F+1)**3/4)**2
            observed = {"FFT_vs_product": abs(original-direct),
                        "FFT_vs_Taylor": abs(original-approx),
                        "product_vs_Taylor": abs(direct-approx),
                        "analytic_truncation_bound": truncation,
                        "absolute_reading": abs(original),
                        "ratio_to_packet_bound": abs(original)/bound}
            for label, number in observed.items():
                stats[name][label] = max(stats[name].get(label, 0.), float(number))
                maximum[label] = max(maximum[label], float(number))
            assert max(abs(original-direct),abs(original-approx),abs(direct-approx)) < 1e-9
            assert abs(original) <= bound + 1e-9
            if name == "dc" and not marked:
                assert abs(original-len(range(left|1,right+1,2))/4) < 1e-9
            comparisons += 1
    assert le < 1e-9 and re < 1e-9 and comparisons == 256
    assert stats["both-forced-singleton"]["absolute_reading"] > 1e-8
    for name in ("incompatible-singleton", "imprimitive-zero"):
        assert stats[name]["absolute_reading"] < 1e-9
    print(json.dumps({"protocol_sha256":sha256(Path(__file__).with_name("protocol.md").read_bytes()).hexdigest(),
                      "blocks":BLOCKS,"row_periods":list(map(math.prod, ROWS)),
                      "overall_odd_period":PERIOD,"local_coefficients_checked":sum(BLOCKS),
                      "soft_row_coefficients_checked":2*sum(map(math.prod, ROWS)),
                      "maximum_local_lookup_error":le,"maximum_row_lookup_error":re,
                      "sharp_packet_comparisons":comparisons,"maximum":dict(maximum),
                      "by_packet":dict(stats)},indent=2, sort_keys=True))


if __name__ == "__main__":
    run()
