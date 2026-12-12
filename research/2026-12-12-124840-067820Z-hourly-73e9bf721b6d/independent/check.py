from fractions import Fraction
from math import gcd, isqrt
import json


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def run():
    X = 100
    primes = [p for p in range(X, 2 * X + 1) if is_prime(p)]
    counts = {"tested": 0, "useful": 0, "negative_power": 0, "positive_power": 0, "adaptive_recovered": 0}
    distinct = set()
    for index, p in enumerate(primes):
        for q in primes[index + 1:]:
            n = p * q
            for r in (3, 5, 7, 11, 17):
                for a in range(1, 7):
                    P = r**a
                    for R in (1, 3, 5, 9, 15, 21, 25, 33, 35, 49, 55):
                        if gcd(r, R) != 1:
                            continue
                        for t in range(a + 1):
                            for u in range(1, R + 1):
                                if R % u:
                                    continue
                                d = r**t * u
                                e = (P * R) // d
                                counts["tested"] += 1
                                F = 9
                                if (p * d - q * e)**2 > 4 * P * F:
                                    continue
                                counts["useful"] += 1
                                counts["negative_power"] += 2 * t < a
                                counts["positive_power"] += 2 * t > a
                                ratio = Fraction(d, e)
                                assert Fraction(1, 2) <= ratio <= 3
                                assert max(ratio.numerator, ratio.denominator) <= 3 * R
                                first = isqrt((n * ratio.denominator) // ratio.numerator)
                                assert abs(first - p) <= 3 * isqrt(F) + 1
                                distinct.add((p, q))
    for p, q in sorted(distinct):
        n = p*q
        found = False
        for den in range(1, 3*55 + 1):
            for num in range(max(1, den//2), min(3*55, 3*den)+1):
                center = isqrt((n*den)//num)
                if any(1 < d < n and n % d == 0 for d in range(max(2, center-10), center+11)):
                    found = True
                    break
            if found:
                break
        assert found
        counts["adaptive_recovered"] += 1
    counts["total_balanced_products"] = len(primes) * (len(primes)-1) // 2
    return counts


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True))
