"""Check rational parent-type weights and the all-unit rotation over finite fields."""
from fractions import Fraction
from itertools import product
import json


def rotations(p):
    inputs = tries = zero_coordinate = max_bad = 0
    for d, x, y in product(range(1, p), range(p), range(p)):
        m = (x*x + d*y*y) % p
        if not m:
            continue
        inputs += 1
        zero_coordinate += int(not x or not y)
        successes = 0
        for t in range(p):
            tries += 1
            den = (1 + d*t*t) % p
            if not den:
                continue
            a = (x*(1-d*t*t)-2*d*y*t) * pow(den, -1, p) % p
            b = (y*(1-d*t*t)+2*x*t) * pow(den, -1, p) % p
            assert (a*a+d*b*b) % p == m
            successes += int(bool(a and b))
        assert successes > 0 and p-successes <= 6
        max_bad = max(max_bad, p-successes)
    worst_z = max(sum(1 for z in range(p) if not z or (m-z*z) % p == 0)
                  for m in range(1, p))
    assert worst_z <= 3
    return dict(prime=p, starting_pairs_and_coefficients=inputs,
                starting_pairs_with_zero=zero_coordinate, parameters=tries,
                worst_rotation_exclusions=max_bad, worst_z_exclusions=worst_z)


def alpha(x, h):
    x = Fraction(x)
    weight = (2 - 1/x)**h
    return weight / (x - 2 + weight)


def spectrum(p, q):
    spectrum = {(): Fraction(1)}
    for _ in range(3):
        children = {}
        for history, mass in spectrum.items():
            count = 1 + sum((i+1)*(2*a+b) for i, (a,b) in enumerate(history)) % 4
            a, b = alpha(p,count), alpha(q,count)
            for i,j in product((0,1), repeat=2):
                children[history+((i,j),)] = mass*(a if i else 1-a)*(b if j else 1-b)
        spectrum = children
    assert sum(spectrum.values()) == 1
    return spectrum


def transcripts(p,q):
    true = spectrum(p,q)
    cases = []
    for scaling in (Fraction(129,128), Fraction(128,129)):
        altered = spectrum(p*scaling,q/scaling)
        least = min(altered[h]/w for h,w in true.items())
        assert least > Fraction(3,4)
        cases.append(dict(scale=str(scaling), histories=len(true),
                          minimum_weight_ratio=round(float(least),10)))
    beta = Fraction(p+q-2,p*q)
    s = Fraction(p+q,p*q)
    for h in range(1,5):
        hit = 1-(1-beta)**(64*(h+1))
        assert hit >= min(1,14*(h+1)*s)/2
    return dict(primes=[p,q], adaptive=cases, successful_gcd_gate_bounds=4)


if __name__ == '__main__':
    print(json.dumps(dict(rotations=[rotations(p) for p in (11,13,17,19)],
                          transcripts=[transcripts(p,q) for p,q in
                                       ((503,509),(1009,5003),(10007,10009))]),
                     sort_keys=True, indent=2))
