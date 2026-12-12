"""Exact finite field checks and a graded, compressed simulation of the scalar."""
import json
from fractions import Fraction
from math import isqrt, prod
from random import Random

import numpy as np
from flint import fmpz


def chi_table(ell):
    chi = [-1] * ell
    chi[0] = 0
    for a in range(1, ell):
        chi[a * a % ell] = 1
    return chi


def next_arm(lower):
    candidate = lower + (3 - lower) % 4
    while not fmpz(candidate).is_prime():
        candidate += 4
    return candidate


def coset(chi, kappa):
    return [t for t in range(1, len(chi)) if chi[t] == kappa]


def public_arm(n, ell):
    chi = chi_table(ell)
    assert n % ell
    kappa = -chi[n % ell]
    ts = coset(chi, kappa)
    weight = sum(ts)
    return chi, ts, weight, weight * (ell - 2)


def native_numerator(p, q, ell, chi, ts):
    orientation = -chi[(p + 1) * q % ell]
    shift = pow(q, -1, ell)
    return orientation * sum(t * chi[(t + shift) % ell] for t in ts)


def residue(n, ell, numerator):
    if numerator % ell == 0:
        return n * n % ell
    k = (ell - 1) // 2
    # Squaring removes both the unknown native orientation and the coset sign.
    return pow(k * k * pow(numerator, -1, ell), 2, ell)


def congruence_checks():
    primes = [ell for ell in range(7, 132, 4) if fmpz(ell).is_prime()]
    counts = {str(sign): 0 for sign in (-1, 1)}
    minimum = maximum = 0
    for ell in primes:
        chi = chi_table(ell)
        k = (ell - 1) // 2
        for kappa in (-1, 1):
            ts = coset(chi, kappa)
            for s in range(1, ell):
                value = sum(t * chi[(t + s) % ell] for t in ts)
                assert value % ell == k * k * kappa * s % ell != 0
                counts[str(kappa)] += 1
                minimum, maximum = min(minimum, value), max(maximum, value)
    return dict(primes=primes, shifts_by_coset=counts, integer_range=[minimum, maximum])


def physical_small():
    arms = [7, 11, 19, 23, 31, 43]
    pairs = [(3, 5), (5, 5), (3, 9), (5, 7), (3, 15), (7, 7),
             (7, 11), (11, 11), (257, 263)]
    records = terms = zeros = exact_arms = 0
    for p, q in pairs:
        n = p * q
        for ell in arms:
            if n % ell == 0:
                continue
            chi, ts, weight, denominator = public_arm(n, ell)
            native = native_numerator(p, q, ell, chi, ts)
            aggregate = 0
            for t in ts:
                signs = []
                for rmod in (t, -t):
                    epsilon = -chi[n * rmod % ell]
                    assert epsilon * rmod % ell == t
                    signed_sum = 0
                    for a in range(2, ell):
                        signed_sum += chi[(a + p) * (a + epsilon * q * rmod) % ell]
                        records += 1
                    assert signed_sum == -chi[(1 + p) * (1 + epsilon * q * rmod) % ell]
                    signs.append(signed_sum)
                assert signs[0] == signs[1]
                aggregate += t * sum(signs)
                terms += 2
            assert Fraction(aggregate, 2 * weight * (ell - 2)) == Fraction(native, denominator)
            assert (native % ell == 0) == ((p + 1) % ell == 0)
            assert residue(n, ell, native) == q * q % ell
            zeros += int(native % ell == 0)
            exact_arms += 1
    assert zeros
    return dict(inputs=[p * q for p, q in pairs], arms=arms, input_arm_pairs=exact_arms,
                paired_residue_classes=terms, native_shift_terms=records, exceptional_arms=zeros)


def weighted_target(ts, total, rng):
    value = rng.randrange(total)
    for t in ts:
        if value < t:
            return t
        value -= t
    raise AssertionError("weight partition")


def draw_prime_pad(n, ell, t, rng):
    lower = ((1 << (ell - 1)) + n - 1) // n
    upper = ((1 << ell) - 1) // n
    spans = []
    for z in (t, ell - t):
        first = lower + (z - lower) % ell
        if first % 2 == 0:
            first += ell
        spans.append((first, max(0, 1 + (upper - first) // (2 * ell))))
    size = sum(count for _, count in spans)
    assert size
    for tests in range(1, 1000001):
        ticket = rng.randrange(size)
        if ticket < spans[0][1]:
            r = spans[0][0] + ticket * 2 * ell
        else:
            r = spans[1][0] + (ticket - spans[0][1]) * 2 * ell
        if fmpz(r).is_prime():
            assert r > n and (n * r).bit_length() == ell
            return r, tests
    raise RuntimeError("prime-pad trial budget exhausted")


def public_arms(n):
    product = 1
    ell = next_arm(max(512, 2 * n.bit_length() + 10))
    arms = []
    while product <= n * n:
        if n % ell == 0:
            raise RuntimeError("public arm gives a native divisor")
        arms.append(ell)
        product *= ell
        ell = next_arm(ell + 1)
    return arms


def blind_decode(n, arms, means):
    value, product = 0, 1
    coefficients = []
    for ell, observed in zip(arms, means, strict=True):
        _, _, _, denominator = public_arm(n, ell)
        scaled = observed * denominator
        # All exact halfway ties go towards the greater integer.
        coefficient = (2 * scaled.numerator + scaled.denominator) // (2 * scaled.denominator)
        coefficients.append(coefficient)
        target = residue(n, ell, coefficient)
        value += (target - value) * pow(product, -1, ell) % ell * product
        product *= ell
    assert product > n * n
    root = isqrt(value)
    verified = root * root == value and 1 < root < n and n % root == 0
    return (root if verified else None), coefficients


def binomial_count(total, mean, rng):
    probability = (1 + mean) / 2
    binary_probability = float(probability)
    cap = 1 << 49
    positive = sum(int(rng.binomial(min(cap, total - start), binary_probability))
                   for start in range(0, total, cap))
    return positive, 2 * abs(Fraction.from_float(binary_probability) - probability)


def large():
    p = 664613997892457936451903530140184963
    q = 996920996838686904677855295210326351
    n = p * q
    arms = public_arms(n)
    pad_rng = Random(12121831)
    stream_rng = [np.random.Generator(np.random.PCG64(seed)) for seed in (12121832, 12121833)]
    means = [[], [], [], []]
    native_coeff = []
    denominators = []
    tested = drawn = total_records = 0
    native_zeros = 0
    max_prob_drift = [Fraction(), Fraction()]
    signed_classes = [0, 0]
    for arm_number, ell in enumerate(arms):
        chi, ts, weight, denominator = public_arm(n, ell)
        denominators.append(denominator)
        native = native_numerator(p, q, ell, chi, ts)
        native_coeff.append(native)
        native_zeros += int(native % ell == 0)
        for _ in range(2):
            t = weighted_target(ts, weight, pad_rng)
            r, tests = draw_prime_pad(n, ell, t, pad_rng)
            epsilon = -chi[r * n % ell]
            assert epsilon * r % ell == t
            assert -chi[(p + 1) * (1 + epsilon * r * q) % ell] == -chi[(p + 1) * q % ell] * chi[(t + pow(q, -1, ell)) % ell]
            signed_classes[int(r % ell != t)] += 1
            drawn += 1
            tested += tests
        natural_mean = Fraction(native, denominator)
        means[0].append(natural_mean + Fraction(1, 4 * denominator))
        means[1].append(natural_mean - Fraction(1, 4 * denominator))
        total = 256 * denominator ** 2
        total_records += total
        errors = [Fraction(), Fraction((-1) ** arm_number, 8 * denominator)]
        for j, (rng, error) in enumerate(zip(stream_rng, errors, strict=True)):
            positive, drift = binomial_count(total, natural_mean + error, rng)
            means[2 + j].append(Fraction(2 * positive - total, total))
            max_prob_drift[j] = max(max_prob_drift[j], denominator * drift)
    runs = []
    for name, row in zip(('exact-plus-quarter', 'exact-minus-quarter', 'sampled-clean', 'sampled-perturbed'), means, strict=True):
        answer, guessed = blind_decode(n, arms, row)
        incorrect = [ell for ell, a, b in zip(arms, guessed, native_coeff, strict=True) if a != b]
        error = max(abs(d * observation - target) for d, observation, target
                    in zip(denominators, row, native_coeff, strict=True))
        runs.append(dict(model=name, returned_factor=str(answer) if answer else None,
                         verified=answer is not None, correct_q=answer == q,
                         wrong_numerators=incorrect, max_numerator_error=str(error)))
    return dict(n=str(n), n_bits=n.bit_length(), arms=arms, product_bits=prod(arms).bit_length(),
                exceptional_arms=native_zeros, paired_prime_pads=drawn, odd_proposals=tested,
                pad_class_counts=signed_classes, conceptual_records_per_sampled_stream=str(total_records),
                max_scaled_binary64_mean_errors=[str(v) for v in max_prob_drift], runs=runs)


if __name__ == '__main__':
    print(json.dumps(dict(congruences=congruence_checks(), native=physical_small(), large=large()),
                     indent=2, sort_keys=True))
