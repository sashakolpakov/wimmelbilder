"""Test input-only arm indexing, with exact perturbed forward scalar readings."""
import json
from fractions import Fraction
from math import gcd, isqrt
from random import Random

from flint import fmpz
from check import draw_prime_pad, native_numerator, next_arm, public_arm, residue, weighted_target


def outer_prime(n, h, rng):
    first = ((1 << (h - 1)) + n - 1) // n
    first += int(first % 2 == 0)
    last = ((1 << h) - 1) // n
    count = (last - first) // 2 + 1
    for trials in range(1, 1000001):
        r = first + 2 * rng.randrange(count)
        if fmpz(r).is_prime():
            assert r > n and (n * r).bit_length() == h
            return r, trials
    raise RuntimeError("outer prime-pad budget exhausted")


def model(M, p, parity):
    ell = next_arm(4 * M.bit_length() + 3)
    chi, ts, _, denominator = public_arm(M, ell)
    numerator = native_numerator(p, M // p, ell, chi, ts)
    return Fraction(4 * numerator + (1 if parity == 0 else -1), 4 * denominator)


def reconstruct(n, records):
    x, modulus = 0, 1
    recovered = []
    for M, observed in records:
        r0, rem = divmod(M, n)
        assert rem == 0 and r0 > n
        ell = next_arm(4 * M.bit_length() + 3)
        _, _, _, denominator = public_arm(M, ell)
        coef = round(denominator * observed)
        mod_q2 = residue(M, ell, coef) * pow(r0, -2, ell) % ell
        recovered.append((ell, mod_q2))
        x += (mod_q2 - x) * pow(modulus, -1, ell) % ell * modulus
        modulus *= ell
    root = isqrt(x)
    passed = modulus > n * n and root * root == x and 1 < root < n and n % root == 0
    return (root if passed else None), recovered


def run():
    p = 664613997892457936451903530140184963
    q = 996920996838686904677855295210326351
    n = p * q
    rng = Random(12121835)
    ell = next_arm(4 * (2 * n.bit_length() + 10) + 3)
    modulus = 1
    example = []
    records = []
    arms = []
    sizes = []
    trials = 0
    while modulus <= n * n:
        h = (ell - 3) // 4
        r0, count = outer_prime(n, h, rng)
        M = n * r0
        assert gcd(ell, M) == 1 and next_arm(4 * M.bit_length() + 3) == ell
        trials += count
        y = model(M, p, len(records) % 2)
        if not records or modulus * ell > n * n:
            chi, ts, weight, _ = public_arm(M, ell)
            t = weighted_target(ts, weight, rng)
            r, tries = draw_prime_pad(M, ell, t, rng)
            epsilon = -chi[M * r % ell]
            assert epsilon * r % ell == t
            actual = -chi[(1 + p) * (1 + epsilon * (M // p) * r) % ell]
            expected = -chi[(1 + p) * (M // p) % ell] * chi[(t + pow(M // p, -1, ell)) % ell]
            assert actual == expected
            example.append(dict(ell=ell, outer_bits=h, inner_padded_bits=(M * r).bit_length(),
                                inner_prime_bits=r.bit_length(), attempts=tries, t=t, signed_native=actual))
        records.append((M, y))
        arms.append(ell)
        sizes.append(M.bit_length())
        modulus *= ell
        ell = next_arm(ell + 1)
    factor, local = reconstruct(n, records)
    return dict(native_bits=n.bit_length(), arms=arms, outer_padded_bits=sizes,
                outer_odd_proposals=trials, certified_outer_pads=len(arms), inner_checks=example,
                crt_bits=modulus.bit_length(), wrong_local_squares=[ell for ell, a in local if a != q*q % ell],
                factor=str(factor) if factor else None, verified=factor is not None, correct_q=factor == q)


if __name__ == '__main__':
    print(json.dumps(run(), indent=2, sort_keys=True))
