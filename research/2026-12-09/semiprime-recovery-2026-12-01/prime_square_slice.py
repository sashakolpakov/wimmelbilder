"""Exact interval counts and rank selection for reduced fractions w/d modulo N.

The denominator d is an odd prime coprime to N and a. Only 0 <= w < H with
d not dividing w are included. Every public entry point that tests primality
requires an exact is_prime(d) callback. Its cost is additional to the square
root and interval arithmetic below. There are at most
1 + floor((d²*(B-1) + |a|*(H-1)²)/N) sheets. Each costs expected polynomial
bit work in the input size; square root extraction for d = 3 mod 4 is
deterministic. The caller-supplied draw(bound) must be uniform on range(bound).
"""

from math import gcd
from secrets import randbelow

from dyadic_square_slice import _check_window, _root_at_rank, _sheet_runs, ceil_div


def _prime_root(value, prime, draw):
    """Return a square root of a known nonzero residue mod prime, or None."""
    if pow(value, (prime - 1) // 2, prime) != 1:
        return None
    if prime % 4 == 3:
        return pow(value, (prime + 1) // 4, prime)

    # Tonelli–Shanks. Exactly half the nonzero residues are nonsquares.
    odd = prime - 1
    power = 0
    while odd % 2 == 0:
        odd //= 2
        power += 1
    while True:
        nonresidue = 1 + draw(prime - 1)
        if pow(nonresidue, (prime - 1) // 2, prime) == prime - 1:
            break
    generator = pow(nonresidue, odd, prime)
    residual = pow(value, odd, prime)
    root = pow(value, (odd + 1) // 2, prime)
    while residual != 1:
        order_bits = 0
        squared = residual
        while squared != 1:
            squared = squared * squared % prime
            order_bits += 1
        correction = pow(generator, 1 << (power - order_bits - 1), prime)
        root = root * correction % prime
        generator = correction * correction % prime
        residual = residual * generator % prime
        power = order_bits
    return root


def _unit_square_progressions(residue, prime, draw):
    """Lift the two roots modulo a certified odd prime to its square."""
    if residue % prime == 0:
        return ()  # Only unit numerators are in this chart.
    root = _prime_root(residue % prime, prime, draw)
    if root is None:
        return ()
    step = ((residue - root * root) // prime) * pow(2 * root, -1, prime) % prime
    lifted = root + prime * step
    period = prime * prime
    # Sorting keeps rank order independent of the random nonresidue used above.
    return tuple((base, period) for base in sorted((lifted, period - lifted)))


def _runs(modulus, start, width, dilation, height, multiplier, draw):
    return _sheet_runs(modulus, start, width, dilation, height, multiplier,
                       lambda residue: _unit_square_progressions(residue, dilation, draw))


def prime_slice_runs(modulus, start, width, dilation, height, multiplier=1, *,
                     is_prime, draw=randbelow):
    """Yield (first w, spacing, count) for a*(w/d)² in the cyclic interval."""
    _check_window(modulus, width, height, multiplier)
    if dilation < 3 or dilation % 2 == 0 or not is_prime(dilation):
        raise ValueError("dilation must be a certified odd prime")
    if gcd(dilation, modulus * multiplier) != 1:
        raise ValueError("dilation must be coprime to the modulus and multiplier")
    yield from _runs(modulus, start, width, dilation, height, multiplier, draw)


def prime_slice_count(*args, **kwargs):
    return sum(count for _, _, count in prime_slice_runs(*args, **kwargs))


def prime_slice_select(rank, modulus, start, width, dilation, height, multiplier=1, *,
                       is_prime, draw=randbelow):
    """Return the root z=w/d mod N at this zero-based rank in run order."""
    runs = prime_slice_runs(modulus, start, width, dilation, height, multiplier,
                            is_prime=is_prime, draw=draw)
    root = _root_at_rank(rank, modulus, dilation, runs)
    if root is None:
        raise IndexError("rank exceeds number of hits")
    return root


def proposal_rank_cap(modulus, width, height, multiplier, low, high):
    """A common upper bound on the hit count of every admissible d in [low, high]."""
    _check_window(modulus, width, height, multiplier)
    if not 1 <= low <= high:
        raise ValueError("the inclusive denominator range must be positive and ordered")
    if height == 0:
        return 0
    sheets = 1 + (high**2 * (width - 1) + abs(multiplier) * (height - 1)**2) // modulus
    return min(height, 2 * sheets * ceil_div(height, low**2))


def prime_slice_proposal(modulus, start, width, height, low, high, multiplier=1, *,
                         is_prime, draw=randbelow):
    """Make one proposal. Return (d, z) for an accepted pair, otherwise None.

    Sample d uniformly from *all integers* in the inclusive range. Each eligible
    pair has raw probability 1/((high-low+1)*proposal_rank_cap(...)).
    Conditional on acceptance the pairs are uniform, including when chart sizes
    differ. If high*(height-1)<modulus, distinct pairs also have distinct z,
    by cross-multiplication and the reduced-fraction condition. There is no
    retry for an empty chart, composite denominator, or unused rank.
    """
    cap = proposal_rank_cap(modulus, width, height, multiplier, low, high)
    if cap == 0:
        return None
    dilation = low + draw(high - low + 1)
    if dilation < 3 or dilation % 2 == 0 or gcd(dilation, modulus * multiplier) != 1:
        return None
    if not is_prime(dilation):
        return None
    rank = draw(cap)
    runs = _runs(modulus, start, width, dilation, height, multiplier, draw)
    root = _root_at_rank(rank, modulus, dilation, runs)
    if root is None:
        return None
    return dilation, root
