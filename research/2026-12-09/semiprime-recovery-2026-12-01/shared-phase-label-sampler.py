"""Draw a public factor or a binary transcript with one shared phase.

Example: python3 shared-phase-label-sampler.py 35 1 2 --phases 0 1/4 --draws 5
Phase offsets are rational turns. Requires python-flint and the adjacent
joint-inversion-frequency-sampler.py modular collision routine.
"""

import argparse
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import chain
from operator import index
from pathlib import Path
from random import SystemRandom

from flint import arb, ctx, fmpz_mod_poly_ctx


def load_collision_factor():
    path = Path(__file__).with_name("joint-inversion-frequency-sampler.py")
    spec = spec_from_file_location("joint_inversion_frequency_sampler", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.collision_factor


collision_factor = load_collision_factor()


def phase_label(turns, rng):
    """Return +1 with probability cos²(π turns), comparing certified intervals."""
    turns %= 1
    if turns == 0:
        return 1
    if turns == Fraction(1, 2):
        return -1
    if turns.denominator == 4:
        return 1 if rng.getrandbits(1) else -1
    bits = prefix = 0
    while True:
        prefix = (prefix << 32) | rng.getrandbits(32)
        bits += 32
        with ctx.workprec(bits + 32):
            angle = arb(turns.numerator) / turns.denominator
            probability = angle.cos_pi() ** 2
            if arb(prefix + 1) / (1 << bits) < probability:
                return 1
            if arb(prefix) / (1 << bits) > probability:
                return -1


def signed_residues(modulus, lags):
    """List all ternary signed sums modulo the public modulus."""
    residues = [0]
    for lag in lags:
        residues = [(value + delta) % modulus for value in residues for delta in (-lag, 0, lag)]
    return residues


def sample_transcript(modulus, policy, max_readings, rng=None):
    """Return a verified proper divisor (int) or a retained sign transcript (tuple).

    policy(history) returns (integer lag, rational phase in turns) or None to
    stop. History is the immutable tuple of earlier signs. At the cutoff no
    further call is made. Policy randomness must be independent of the private
    simulation tape. For comparison with a hidden prime dividing a squarefree
    semiprime, every retained leaf has its ideal *unconditional* probability.

    On a realized length v, screening builds at most 2*3**ceil(v/2) residues.
    Runtime and storage grow with that count.
    """
    modulus, max_readings = index(modulus), index(max_readings)
    if modulus < 3 or modulus % 2 == 0:
        raise ValueError("The modulus must be odd and at least 3.")
    if max_readings < 0:
        raise ValueError("The reading limit must be nonnegative.")
    if rng is None:
        rng = SystemRandom()
    frequency = rng.randrange(modulus)
    lags = []
    labels = []
    for _ in range(max_readings):
        action = policy(tuple(labels))
        if action is None:
            break
        lag, phase = action
        lag = index(lag) % modulus
        if not isinstance(phase, (int, Fraction)):
            raise TypeError("Phase must be an integer or a Fraction in turns.")
        turns = Fraction((lag * frequency) % modulus, modulus) + phase
        labels.append(phase_label(turns, rng))
        lags.append(lag)

    mid = len(lags) // 2
    left = signed_residues(modulus, lags[:mid])
    # Each ternary list contains both signs independently, so the right list
    # is its own negative. Cross-list differences cover every full signed sum.
    right = signed_residues(modulus, lags[mid:])
    factor = collision_factor(modulus, chain(left, right), fmpz_mod_poly_ctx(modulus))
    if factor is None:
        return tuple(labels)
    if not 1 < factor < modulus or modulus % factor:
        raise ArithmeticError("Invalid divisor returned by the collision screen.")
    return factor


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("modulus", type=int)
    parser.add_argument("lags", nargs="+", type=int)
    parser.add_argument("--phases", nargs="+", help="one rational in turns per lag (default: zero)")
    parser.add_argument("--max-readings", type=int, help="stop after this many of the given lags")
    parser.add_argument("--draws", type=int, default=1)
    args = parser.parse_args()
    if args.draws < 1:
        parser.error("--draws must be positive")
    try:
        phases = [Fraction(x) for x in args.phases] if args.phases else [0] * len(args.lags)
    except (ValueError, ZeroDivisionError) as error:
        parser.error(str(error))
    if len(phases) != len(args.lags):
        parser.error("--phases must have one entry per lag")
    actions = list(zip(args.lags, phases))

    def schedule(history):
        return actions[len(history)] if len(history) < len(actions) else None

    limit = len(actions) if args.max_readings is None else args.max_readings
    random_bits = SystemRandom()
    try:
        for _ in range(args.draws):
            result = sample_transcript(args.modulus, schedule, limit, random_bits)
            if isinstance(result, int):
                print("factor", result)
            else:
                print("labels", *("+" if label == 1 else "-" for label in result))
    except ValueError as error:
        parser.error(str(error))
