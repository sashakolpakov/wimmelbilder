"""Exact common-rank conditional labels; standard-library reference implementation.

Promises: n is composite and coprime to 6; C>0 and n*C has the same
least prime as n.  Defaults to C=n, which preserves this promise.
No factors are inputs. Rare repair is intentionally numerical trial division.
"""
from fractions import Fraction
from math import gcd, isqrt
from random import SystemRandom


def ceildiv(a, b):
    return -((-a) // b)


def least_prime(n, diagnostic=None):
    trials = 0
    for d in range(5, isqrt(n) + 1, 2):
        trials += 1
        if n % d == 0:
            if diagnostic is not None:
                diagnostic['trial_divisions'] = trials
            return d
    raise ValueError('compositeness promise violated')


def exact_cdf(n, C, k, ell, v, cuts, p):
    """Repair arithmetic. p must be the verified least prime of n."""
    q, s = n // p, (p - 1) // 2
    den = q * s * (s - 1)
    result = []
    for t in cuts:
        count = 0
        for w in range(1 - s, s - 1):
            multiplicity = min(s - 1, s - 2 - w) - max(0, -w) + 1
            z = k * (p * v + 2 * w) + ell * n * v
            count += multiplicity * (ceildiv(t - z, p * C)
                                     - ceildiv(-z, p * C))
        result.append(Fraction(count, den))
    return result


def sample(n, cuts, k=1, ell=0, C=None, v=None, rng=None, diagnostic=None):
    """Return (v, label), equivalently full second coordinate B=n*v.

    cuts must include 0 and n*C, strictly increasing. label is zero-based.
    rng=None uses SystemRandom; seeded RNGs give illustrative exact replays.
    diagnostic is optional caller-owned instrumentation, not part of the report.
    """
    if not isinstance(n, int) or n < 25 or gcd(n, 6) != 1:
        raise ValueError('requires composite n>=25 coprime to 6')
    C = n if C is None else C
    if not isinstance(C, int) or C < 1:
        raise ValueError('C must be positive')
    if not isinstance(k, int) or not isinstance(ell, int) or gcd(k, n) != 1:
        raise ValueError('integer k,ell and gcd(k,n)=1 required')
    cuts = tuple(cuts)
    if (len(cuts) < 2 or cuts[0] != 0 or cuts[-1] != n * C
            or any(not isinstance(x, int) for x in cuts)
            or any(x >= y for x, y in zip(cuts, cuts[1:]))):
        raise ValueError('cuts must strictly partition [0,n*C)')
    if v is not None and (not isinstance(v, int) or not 0 <= v < C):
        raise ValueError('prescribed v outside [0,C)')
    rng = SystemRandom() if rng is None else rng
    if v is None:
        v = rng.randrange(C)
    bits = 2 * n.bit_length() + len(cuts).bit_length() + 8
    prefix = rng.getrandbits(bits)
    lo, hi = Fraction(prefix, 1 << bits), Fraction(prefix + 1, 1 << bits)
    ref = [Fraction(t, n * C) for t in cuts]
    delta = Fraction(1, isqrt(n))
    fast = all(hi < c - delta or lo > c + delta for c in ref[1:-1])
    if fast:
        cdf = ref
        branch = 'fast'
    else:
        p = least_prime(n, diagnostic)
        cdf = exact_cdf(n, C, k, ell, v, cuts, p)
        branch = 'repair'
    while True:
        for label in range(len(cuts) - 1):
            if cdf[label] <= lo and hi <= cdf[label + 1]:
                if diagnostic is not None:
                    diagnostic.update(branch=branch, ticket_prefix=prefix,
                                      ticket_bits=bits)
                return v, label
        prefix = (prefix << 32) | rng.getrandbits(32)
        bits += 32
        lo, hi = Fraction(prefix, 1 << bits), Fraction(prefix + 1, 1 << bits)


def nearest_integer(x):
    return (2 * x.numerator + x.denominator) // (2 * x.denominator)


def decode_first(n, mean):
    """Verify a candidate from an externally supplied fine scalar mean."""
    a = Fraction(n, 2) * (Fraction(1, 2) - Fraction(2, n) - mean)
    if a <= 0:
        return None
    p = nearest_integer(1 / a) + 1
    return p if 1 < p < n and n % p == 0 else None


def decode_rectangle(n, mean):
    """For the unconditioned rectangle on C=n, not its conditional half."""
    p = nearest_integer(Fraction(4 * n * n, n - 3) * mean - n)
    return p if 1 < p < n and n % p == 0 else None


if __name__ == '__main__':
    import argparse
    import json
    from random import Random
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int)
    parser.add_argument('--C', type=int)
    parser.add_argument('--k', type=int, default=1)
    parser.add_argument('--ell', type=int, default=0)
    parser.add_argument('--v', type=int)
    parser.add_argument('--cuts', type=int, nargs='+', required=True)
    parser.add_argument('--draws', type=int, default=1)
    parser.add_argument('--seed', type=int)
    args = parser.parse_args()
    if args.draws <= 0:
        parser.error('--draws must be positive')
    rng = SystemRandom() if args.seed is None else Random(args.seed)
    for _ in range(args.draws):
        v, label = sample(args.n, args.cuts, args.k, args.ell,
                          args.C, args.v, rng)
        print(json.dumps(dict(v=v, B=args.n*v, label=label)))
