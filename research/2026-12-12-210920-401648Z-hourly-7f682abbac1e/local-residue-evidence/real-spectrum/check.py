"""Certified real-band grades, with small exact rational cross-checks."""
import hashlib
import json
from math import gcd
from flint import arb, ctx, fmpq, fmpq_poly


def weight(n, k, j):
    if j == 0:
        return arb(1)
    value = 2 * (arb(j) / n).sin_pi()
    return arb(n) / (n + value ** (2 * n * k))


def full_mean(n, k):
    return sum((weight(n, k, j) for j in range(n)), arb(0)) / n


def band_mean(n, k, bits):
    radius = (bits + 2 * n.bit_length() + 8 + 4 * k - 1) // (4 * k)
    sites = set()
    for center_numerator in [n, 5 * n]:
        left = max(0, (center_numerator - 6 * radius + 5) // 6)
        right = min(n - 1, (center_numerator + 6 * radius) // 6)
        sites.update(range(left, right + 1))
    total = arb(1 + 2 * (n // 6))
    for j in sorted(sites):
        step = int(6 * j < n or 6 * j > 5 * n)
        total += weight(n, k, j) - step
    return total / n, radius, len(sites)


rows = []
for n in [3, 5, 9, 15, 35, 77, 101, 239]:
    for k in [1, 3, n * n]:
        for bits in [16, 40]:
            ctx.prec = bits + 160 + 8 * n.bit_length() + k.bit_length()
            full = full_mean(n, k)
            band, radius, count = band_mean(n, k, bits)
            assert abs(full - band) < arb(2) ** -bits
            quantized = (full * 2 ** (bits + 4)).floor().unique_fmpz()
            assert quantized is not None
            rows.append({"n": n, "k": k, "M": 2 * n * k, "requested_bits": bits,
                         "boundary_radius": radius, "retained_sites": count,
                         "full_grid_sites": n, "certified_absolute_error_less_than_2_to_minus_b": True,
                         "certified_full_mean_floor_scaled_by_2_to_b_plus_4": int(quantized)})


def cyclic_multiply(a, b):
    n = len(a)
    c = [0] * n
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            c[(i + j) % n] += v * w
    return c


def cyclic_integer_power(n, exponent):
    ans = [1] + [0] * (n - 1)
    base = [-1, 1] + [0] * (n - 2)
    while exponent:
        if exponent & 1:
            ans = cyclic_multiply(ans, base)
        exponent >>= 1
        if exponent:
            base = cyclic_multiply(base, base)
    return ans


exact = []
for n in [3, 5, 7, 9, 15]:
    M = 2 * n ** 3
    power = cyclic_integer_power(n, M)
    denominator_coefficients = [-v for v in power]
    denominator_coefficients[0] += n
    den_poly = fmpq_poly(denominator_coefficients)
    modulus = fmpq_poly([-1] + [0] * (n - 1) + [1])
    g, inverse, _ = den_poly.xgcd(modulus)
    assert g == 1 and (den_poly * inverse) % modulus == 1
    value = n * inverse[0]
    numerator = int(value.numerator)
    denominator = int(value.denominator)
    limit = fmpq(1 + 2 * (n // 6), n)
    difference = value - limit
    assert difference != 0
    assert gcd(denominator, n) == 1
    ctx.prec = 256 + 8 * n.bit_length()
    full = full_mean(n, n * n)
    assert full.contains(value)
    assert abs(arb(difference)) < (-arb(n * n) / 2).exp()
    assert arb(denominator).log() > arb(n * n) / 2 - arb(n).log()
    digest = hashlib.sha256((hex(numerator) + "/" + hex(denominator)).encode()).hexdigest()
    exact.append({"n": n, "M": M, "numerator_bits": numerator.bit_length(),
                  "denominator_bits": denominator.bit_length(), "denominator_coprime_n": True,
                  "exact_rational_hex_pair_sha256": digest,
                  "step_limit": str(limit), "difference_sign": 1 if difference > 0 else -1,
                  "exact_error_below_exp_minus_n_squared_over_2": True,
                  "log_denominator_exceeds_n_squared_over_2_minus_log_n": True,
                  "full_spectral_ball_contains_exact_rational": True})

print(json.dumps({"status": "PASS", "real_band_cases": rows, "exact_rational_cases": exact,
                  "scope": "Certified real approximation and small fully paid rational inversions; no native or n-adic reading."},
                 sort_keys=True, indent=2))
