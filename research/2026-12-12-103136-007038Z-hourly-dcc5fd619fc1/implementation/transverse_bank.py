"""Sample hidden quadratic evaluations and prescribed transverse coefficient marks.

sample(n, h, marks) accepts any odd n > 1, h >= 1 and a dictionary mapping
zero-based row indices to (a,b). A mark is a*A+b*B for f(X)=X**2+A*X+B.
Each a-b must be a unit modulo n. No prime factors, radical or promise of
squarefreeness are inputs. The output is the distribution in the accompanying
projection theorem up to its stated total-variation error.
"""
import argparse
import json
import math
import random
from dataclasses import asdict, dataclass


@dataclass(frozen=True)
class Draw:
    values: tuple
    marks: dict
    # The theorem certifies TV <= 2**(-certified_fractional_bits).
    certified_fractional_bits: int


def _prime_powers(value, max_base=None):
    """Trial division on the chosen small bases, or on an occasional random gcd."""
    base = 3
    while base * base <= value and (max_base is None or base <= max_base):
        if value % base == 0:
            power = base
            value //= base
            while value % base == 0:
                power *= base
                value //= base
            yield base, power
        base += 2
    if value > 1 and (max_base is None or value <= max_base):
        yield value, value


def _unit(modulus, rng):
    while True:
        candidate = rng.randrange(modulus)
        if math.gcd(candidate, modulus) == 1:
            return candidate


def _append_crt(value, modulus, component, other, inverse):
    return value + modulus * (((component - value) * inverse) % other)


def _collapsed_value(modulus, rng):
    """Sample a field zero with probability 1/(2p-1) independently at each prime."""
    divisor = math.gcd(rng.randrange(modulus), modulus)
    zero_modulus = 1
    zero_radical = 1
    for prime, _ in _prime_powers(divisor):
        if rng.randrange(2 * prime - 1) < prime:
            power = prime
            while modulus % (power * prime) == 0:
                power *= prime
            zero_modulus *= power
            zero_radical *= prime
    other = modulus // zero_modulus
    zero_value = zero_radical * rng.randrange(zero_modulus // zero_radical)
    if other == 1:
        return zero_value
    square = pow(_unit(other, rng), 2, other)
    return _append_crt(zero_value, zero_modulus, square, other, pow(zero_modulus, -1, other))


def _small_component(p, power, h, marks, rng):
    """Exact posterior over one known prime power, sharing the full parent lift."""
    coincident_weight = (2*p - 1)**h
    other_weight = (p-2)*p**h
    coincident = rng.randrange(coincident_weight + other_weight) < coincident_weight
    u = 1 if coincident else rng.randrange(2, p)
    parent = u + p*rng.randrange(power // p)
    v = u*u % p
    values, marked = [], {}
    for i in range(h):
        if coincident:
            value_at_one = 0 if rng.randrange(2*p-1) == 0 else pow(rng.randrange(1, p), 2, p)
            linear = rng.randrange(p)
            constant = (value_at_one - 1 - linear) % p
        else:
            first = pow(rng.randrange(p), 2, p)
            second = pow(rng.randrange(p), 2, p)
            linear = (second - v*v - first + u*u) * pow(v-u, -1, p) % p
            constant = (first - u*u - linear*u) % p
        linear += p*rng.randrange(power // p)
        constant += p*rng.randrange(power // p)
        values.append(((parent+linear)*parent+constant) % power)
        if i in marks:
            a,b = marks[i]
            marked[i] = (a*linear+b*constant) % power
    return values, marked


def sample(n, h, marks, *, rng=None):
    if type(n) is not int or n <= 1 or n % 2 == 0:
        raise ValueError("n must be an odd integer greater than one")
    if type(h) is not int or h < 1:
        raise ValueError("h must be a positive integer")
    marks = dict(marks)
    for row, pair in marks.items():
        if type(row) is not int or not 0 <= row < h:
            raise ValueError("mark indices must be zero-based row indices")
        a,b = pair
        if type(a) is not int or type(b) is not int or math.gcd(a-b,n) != 1:
            raise ValueError("each mark requires integer coefficients with a-b a unit modulo n")
    if rng is None:
        rng = random.SystemRandom()
    cutoff = max(8, 4*h)
    values = [0]*h
    result_marks = dict.fromkeys(marks, 0)
    modulus = 1
    for p, power in _prime_powers(n, cutoff):
        local_values, local_marks = _small_component(p, power, h, marks, rng)
        inverse = pow(modulus, -1, power)
        for i, local in enumerate(local_values):
            values[i] = _append_crt(values[i], modulus, local, power, inverse)
        for i, local in local_marks.items():
            result_marks[i] = _append_crt(result_marks[i], modulus, local, power, inverse)
        modulus *= power
    rough = n // modulus
    if rough > 1:
        inverse = pow(modulus, -1, rough)
        for i in range(h):
            local = _collapsed_value(rough, rng)
            values[i] = _append_crt(values[i], modulus, local, rough, inverse)
            if i in marks:
                result_marks[i] = _append_crt(result_marks[i], modulus, rng.randrange(rough), rough, inverse)
    # ceil(log2(2n)) and ceil(log2(16 L)) without floating point.
    length = (2*n-1).bit_length()
    overhead = (16*length-1).bit_length()
    bits = max(0, (h-len(marks))//2 - overhead)
    return Draw(tuple(values), result_marks, bits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("h", type=int)
    parser.add_argument("--mark", action="append", type=int, nargs=3, default=[],
                        metavar=("ROW", "a", "b"), help="return a*A+b*B on this row; repeatable")
    parser.add_argument("--seed", type=int, help="deterministic replay")
    args = parser.parse_args()
    marks = {i:(a,b) for i,a,b in args.mark}
    if len(marks) != len(args.mark):
        parser.error("a row can have at most one coefficient mark")
    rng = random.Random(args.seed) if args.seed is not None else None
    print(json.dumps(asdict(sample(args.n, args.h, marks, rng=rng)), sort_keys=True))


if __name__ == "__main__":
    main()
