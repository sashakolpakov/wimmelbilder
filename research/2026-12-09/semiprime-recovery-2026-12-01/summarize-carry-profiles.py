"""Certify Fourier summaries from check-carry-profiles.cpp's exact JSON lines."""

from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from math import factorial, gcd
import json
import sys

SCALE = 1 << 96


def arctan_reciprocal(denominator, terms):
    return sum(
        Fraction((-1) ** j, (2 * j + 1) * denominator ** (2 * j + 1))
        for j in range(terms)
    )


@lru_cache(maxsize=None)
def roots(n):
    # Machin's identity with alternating-series remainders, then |theta| < 1.
    pi_approx = 16 * arctan_reciprocal(5, 35) - 4 * arctan_reciprocal(239, 20)
    theta = 2 * pi_approx / n
    cosine = sum((-1) ** j * theta ** (2 * j) / factorial(2 * j)
                 for j in range(32))
    sine = sum((-1) ** j * theta ** (2 * j + 1) / factorial(2 * j + 1)
               for j in range(32))
    c, s = round(SCALE * cosine), round(SCALE * sine)
    out = [(SCALE, 0)]
    for _ in range(1, n):
        a, b = out[-1]
        out.append(
            ((a * c - b * s + SCALE // 2) // SCALE,
             (a * s + b * c + SCALE // 2) // SCALE)
        )
    # The first root is within 2/SCALE and each recurrence rounds within
    # 1/SCALE in complex norm. For these fixture sizes 8n/SCALE bounds
    # the accumulated complex error at every tabulated root.
    return out


def fourier(profile, table):
    n = len(profile)
    for k in range(n):
        real = imaginary = index = 0
        for value in profile:
            c, s = table[index]
            real += c * value
            imaginary += s * value
            index += k
            if index >= n:
                index -= n
        yield real, imaginary


def magnitude(squared, denominator):
    return Decimal(squared).sqrt() / Decimal(denominator)


def summarize(record):
    n = record["N"]
    s = record["s"]
    result = {"N": n, "s": s, "words": record["words"]}
    columns = zip(*record["profiles"])
    labels = ("raw", "last-coefficients-plus-N", "linear-last-square-control")
    for label, profile in zip(labels, columns):
        denominator = 4 * n ** (6 if label == labels[2] else 7)
        approximate = list(fourier(profile, roots(n)))
        powers = [real * real + imaginary * imaginary
                  for real, imaginary in approximate]
        selected, other, generic = [], [], []
        for k in range(1, n):
            support_denominator = n // gcd(k, n)
            if support_denominator == s:
                selected.append(k)
            elif support_denominator != n:
                other.append(k)
            else:
                generic.append(k)
        total_denominator = denominator * SCALE
        error = Fraction(8 * n * sum(abs(x) for x in profile), total_denominator)
        with localcontext() as context:
            context.prec = 32
            out = {
                "DC": f"{Decimal(approximate[0][0]) / total_denominator:.10g}",
                "selected_min": f"{magnitude(min(powers[k] for k in selected), total_denominator):.10g}",
                "selected_max": f"{magnitude(max(powers[k] for k in selected), total_denominator):.10g}",
                "other_proper_max": f"{magnitude(max(powers[k] for k in other), total_denominator):.10g}",
                "unit_max": f"{magnitude(max(powers[k] for k in generic), total_denominator):.10g}",
                "mode_error_before_display": f"{2 * Decimal(error.numerator) / error.denominator:.3g}",
            }
        if label == labels[2]:
            assert approximate[0] == (0, 0)
            # All k tested against the analytic disk around -1/(3s^2)
            # on the selected modes and zero elsewhere.
            if not all(
                (Fraction(real, total_denominator)
                 + (Fraction(1, 3 * s * s) if k and n // gcd(k, n) == s else 0)) ** 2
                + Fraction(imaginary, total_denominator) ** 2
                <= (Fraction(1, 6 * n * n) - error) ** 2
                for k, (real, imaginary) in enumerate(approximate)
            ):
                raise AssertionError("controlled coefficient exceeds certified error bound")
        result[label] = out
    return result


if __name__ == "__main__":
    for line in sys.stdin:
        print(json.dumps(summarize(json.loads(line)), sort_keys=True))
