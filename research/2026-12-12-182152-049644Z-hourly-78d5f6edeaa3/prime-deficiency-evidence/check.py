#!/usr/bin/env python3
"""Exact registered controls; standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, isqrt
import json


def chi(a, ell):
    a %= ell
    return 0 if a == 0 else (1 if pow(a, (ell-1)//2, ell) == 1 else -1)


def coordinates(d, ell):
    return [c for c in range(ell) if chi(c*c-4*d, ell) == 1]


def field_controls():
    report = []
    for ell in (7, 11, 19, 31, 43):
        cells = 0
        max_gain = F(0)
        correlations = []
        for d in range(1, ell):
            if chi(d, ell) != -1:
                continue
            C = coordinates(d, ell)
            size = len(C)
            w = F(1, size)
            means = {}
            for c in C:
                mean = F(sum(chi(c+s, ell) for s in C), size)
                # Separate literal affine-point census, plus the point at infinity.
                count = 1 + sum((y*y-(x*x-4*d)*(x+c)) % ell == 0
                                for x in range(ell) for y in range(ell))
                cubic = F(count-ell-1, ell-1)
                assert mean == cubic and mean*mean <= F(4*ell, (ell-1)**2)
                values = [chi(c+s, ell) for s in C]
                base = sum((F(abs(v), 2) for v in values), F())/size
                best = min(sum((F(abs(v-z), 2) for v in values), F())/size
                           for z in (-1, 0, 1))
                gain = base-best
                assert gain == max(F(0), (abs(mean)-w)/2)
                max_gain = max(max_gain, gain)
                means[c] = mean
                cells += 1
            for s in C:
                correlations.append(sum((means[c]*chi(c+s, ell) for c in C), F())/size)
        report.append({'ell': ell, 'literal_curve_cells': cells,
                       'largest_conditional_orientation_gain': str(max_gain),
                       'posterior_mean_native_correlation_range':
                       [str(min(correlations)), str(max(correlations))]})
    return report


def character_controls():
    report = []
    for modulus, primes in ((7, (7,)), (49, (7,)), (77, (7, 11)), (231, (3, 7, 11))):
        units = [a for a in range(1, modulus) if gcd(a, modulus) == 1]
        inverses = {a: pow(a, -1, modulus) for a in units}
        checks = 0
        for mask in range(1, 1 << len(primes)):
            characters = {}
            for a in units:
                value = 1
                for i, ell in enumerate(primes):
                    if mask >> i & 1:
                        value *= chi(a, ell)
                characters[a] = value
            for D in units:
                for ell in primes:
                    eps = -chi(D, ell)
                    weights = {s: 0 for s in coordinates(eps*D, ell)}
                    for a in units:
                        b = D*inverses[a] % modulus
                        weight = (3-characters[a])*(5-4*characters[b])
                        weights[(a+eps*b) % ell] += weight
                    assert len(set(weights.values())) == 1
                    checks += 1
        report.append({'modulus': modulus, 'prime_arms': primes,
                       'conditional_trace_checks': checks})
    return report


def native_law(size, exceptional):
    out = []
    for c in range(size):
        out.extend((F(1, size), F(0), F(0)) if c == exceptional
                   else (F(0), F(1, 2*size), F(1, 2*size)))
    return out


def median_controls():
    report = []
    for size in (3, 5, 9):
        priors = [([1]*size, 'uniform'), ([1]+[0]*(size-1), 'point'),
                  ([size-1]+[1]*(size-1), 'half'),
                  ([2*size]+[1]*(size-1), 'majority')]
        laws = [native_law(size, i) for i in range(size)]
        fair = [v for _ in range(size) for v in (F(0), F(1, 2*size), F(1, 2*size))]
        for weights, name in priors:
            prior = [F(a, sum(weights)) for a in weights]
            # Minimize separately over every one-dimensional piecewise-linear function.
            lower = F(0)
            for cell in range(3*size):
                breakpoints = {law[cell] for law in laws}
                lower += min(sum((prior[i]*abs(laws[i][cell]-v) for i in range(size)), F())
                             for v in breakpoints)/2
            expected = F(1, size)*min(F(1), 2*(1-max(prior)))
            candidate = laws[prior.index(max(prior))] if max(prior) > F(1, 2) else fair
            assert sum(candidate) == 1
            attained = sum((prior[i]*sum((abs(x-y) for x, y in zip(laws[i], candidate)), F())/2
                            for i in range(size)), F())
            assert lower == attained == expected
            report.append({'trace_count': size, 'prior': name, 'optimal_TV': str(expected)})
    return report


def primes_up_to(bound):
    ok = bytearray(b'\1')*(bound+1)
    ok[:2] = b'\0\0'
    for a in range(2, isqrt(bound)+1):
        if ok[a]:
            ok[a*a:bound+1:a] = b'\0'*((bound-a*a)//a+1)
    return [a for a in range(2, bound+1) if ok[a]]


def prime_census(P, modulus):
    primes = primes_up_to(2*P)
    left = [p for p in primes if P <= p < 3*P//2]
    right = [q for q in primes if 3*P//2 <= q < 2*P]
    data = {ell: defaultdict(Counter) for ell in (7, 11)}
    for p in left:
        for q in right:
            n = p*q
            assert p < q < 2*p and gcd(n, modulus) == 1
            for ell in data:
                eps = -chi(n, ell)
                data[ell][n % modulus][(p+eps*q) % ell] += 1
    report = []
    total = len(left)*len(right)
    for ell, classes in data.items():
        largest, where = max((F(max(count.values()), sum(count.values())), D)
                             for D, count in classes.items())
        gain = F(0)
        for count in classes.values():
            size = sum(count.values())
            maximum = max(count.values())
            gain += F(size, total)*F(2, ell-1)*max(F(0), F(2*maximum-size, size))
        report.append({'ell': ell, 'product_classes': len(classes),
                       'largest_trace_atom': str(largest), 'class_at_maximum': where,
                       'exact_optimal_average_TV_gain': str(gain)})
    return {'P': P, 'public_modulus': modulus, 'native_prime_counts': [len(left), len(right)],
            'actual_balanced_pairs': total, 'arm_results': report}


def adverse_example():
    p, q, ell = 1009, 1013, 11
    n = p*q
    eps = -chi(n, ell)
    d, s = eps*n % ell, (p+eps*q) % ell
    C = coordinates(d, ell)
    means = {c: F(sum(chi(c+t, ell) for t in C), len(C)) for c in C}
    w = F(1, len(C))
    rule = {c: (1 if means[c] > w else -1 if means[c] < -w else 0) for c in C}
    baseline = sum((F(abs(chi(c+s, ell)), 2) for c in C), F())/len(C)
    error = sum((F(abs(chi(c+s, ell)-rule[c]), 2) for c in C), F())/len(C)
    assert baseline == F(2, 5) and error == F(3, 5)
    return {'n': n, 'p': p, 'q': q, 'ell': ell, 'epsilon': eps, 'd': d, 'trace': s,
            'coordinates': C, 'public_means': {c: str(v) for c, v in means.items()},
            'public_rule': rule, 'native_fair_error': str(baseline),
            'native_public_rule_error': str(error)}


def main():
    result = {'scope': 'Exact finite arithmetic only; no numerical AP theorem or all-input computational lower bound.',
              'fields': field_controls(), 'exceptional_models': character_controls(),
              'TV_medians': median_controls(),
              'disclosed_census_replay': prime_census(4096, 231),
              'held_out_censuses': [prime_census(8192, 231), prime_census(8192, 385)],
              'adverse_actual_input': adverse_example()}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
