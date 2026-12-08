"""Independent finite fiber counts for the coherent four-arm identity."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json


def character(a, prime):
    value = pow(a % prime, (prime - 1) // 2, prime)
    return -1 if value == prime - 1 else value


def fiber_count(prime, coefficient, lag):
    roots = [0] * prime
    for z in range(prime):
        roots[z * z % prime] += 1
    return sum(
        roots[(x0 * x0 + x1 * x1 - coefficient * x3 * x3 - lag) % prime]
        for x0 in range(prime)
        for x1 in range(prime)
        for x3 in range(prime)
    )


def check():
    p, q = 31, 37
    modulus = p * q
    generators = [
        next(a for a in range(1, modulus)
             if (character(a, p), character(a, q)) == signs)
        for signs in [(-1, 1), (1, -1)]
    ]
    words = [1, generators[0], generators[1], generators[0] * generators[1] % modulus]
    local_checks = signed_checks = 0
    for lag in [1, 5]:
        counts = []
        for coefficient in words:
            local = []
            for prime in [p, q]:
                count = fiber_count(prime, coefficient, lag)
                assert count == prime ** 3 - character(coefficient, prime) * prime
                local.append(count)
                local_checks += 1
            counts.append(local[0] * local[1])
        for tag in [1, 2, 3]:
            signed_count = sum(
                (-1) ** ((tag & word).bit_count()) * count
                for word, count in enumerate(counts)
            )
            conductor = (p if tag & 1 else 1) * (q if tag & 2 else 1)
            expected = Fraction((-1) ** tag.bit_count(), conductor ** 2)
            assert Fraction(signed_count, 4 * modulus ** 3) == expected
            signed_checks += 1
    base = Path(__file__).resolve().parent
    report = {
        "scope": "Finite direct quadratic-fiber counts and signed CRT means; not a runtime theorem",
        "primes": [p, q],
        "generators": generators,
        "local_fiber_counts": local_checks,
        "signed_CRT_means": signed_checks,
        "result": "all matched",
        "proof_sha256": sha256((base / "coherent-four-arm-lift-readings.md").read_bytes()).hexdigest(),
    }
    (base / "coherent-four-arm-count-check-2026-12-07.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


if __name__ == "__main__":
    print(json.dumps(check()))
