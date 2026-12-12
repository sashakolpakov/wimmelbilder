"""Exhaustive arithmetic controls for the preregistered signed features."""
import json
from fractions import Fraction
from math import gcd, isqrt
from statistics import mean


def prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    return all(n % t for t in range(3, isqrt(n) + 1, 2))


def next_prime(n):
    while not prime(n):
        n += 1
    return n


def floor_sum(n, mod, a, b):
    qa, a = divmod(a, mod)
    qb, b = divmod(b, mod)
    answer = qa * n * (n - 1) // 2 + qb * n
    while True:
        y = a * n + b
        if y < mod:
            return answer
        n, b = divmod(y, mod)
        mod, a = a, mod
        qa, a = divmod(a, mod)
        qb, b = divmod(b, mod)
        answer += qa * n * (n - 1) // 2 + qb * n


def wave(x, m):
    return 1 if 2 * (x % m) < m else -1


def agreement(m, slope, shift):
    """Exact sum of g(x)g(slope*x+shift), with first carrier a unit."""
    k = (m + 1) // 2
    hits = floor_sum(k, m, slope, shift) - floor_sum(k, m, slope, shift - k)
    all_hits = k if slope % m else (m if wave(shift, m) == 1 else 0)
    return m + 4 * hits - 2 * k - 2 * all_hits


def envelope(m, slope):
    """Maximum over all translations and sign flips of a half-window."""
    if not slope % m:
        return 1
    k = (m + 1) // 2
    row = [wave(j * pow(slope, -1, m), m) for j in range(m)]
    window = sum(row[:k])
    best = abs(2 * window - 1)
    for j in range(1, m):
        window += row[(j - 1 + k) % m] - row[j - 1]
        best = max(best, abs(2 * window - 1))
    return best


def convergent(n):
    a0 = isqrt(n)
    m, d, a = 0, 1, a0
    h2, h1, k2, k1 = 0, 1, 1, 0
    for _ in range(3):
        h2, h1 = h1, a * h1 + h2
        k2, k1 = k1, a * k1 + k2
        m = d * a - m
        d = (n - m * m) // d
        a = (a0 + m) // d
    return h1, k1


def public_features(n):
    d = isqrt(n)
    ceilrt = isqrt(2 * n - 1) + 1
    return d, ceilrt - d, convergent(n)


def short_checks():
    rectangles = envelopes = incidences = 0
    for ell in [j for j in range(3, 30, 2) if prime(j)]:
        for slope in range(ell):
            direct = []
            for shift in range(ell):
                s = sum(wave(j, ell) * wave(j * slope + shift, ell) for j in range(ell))
                assert s == agreement(ell, slope, shift)
                direct.append(s)
                rectangles += 1
            assert max(map(abs, direct)) == envelope(ell, slope)
            envelopes += 1
        for q in range(1, ell):
            for h in range(-3, 4):
                for k in [-3, -2, -1, 1, 2, 3]:
                    if k % ell == 0:
                        continue
                    x = -h * q * pow(k, -1, ell) % ell
                    for n in [15, 21, 35]:
                        condition = (x * x - n) % ell == 0
                        assert condition == ((h * h * q * q - n * k * k) % ell == 0)
                        incidences += 1
    return dict(rectangles=rectangles, translation_envelopes=envelopes, quadratic_incidences=incidences)


def calc_arm(n, q, ell, features):
    d, e, (ca, cb) = features
    inv_q = pow(q, -1, ell)
    m = (ell - 1) // 4
    zs = [r for r in range(ell) if (r * r - n) % ell == 0]
    root = min(zs) if zs else 1
    signed = {'constant': 1, 'd': agreement(ell, d * inv_q % ell, 0),
              'e_shift': agreement(ell, e * inv_q % ell, m),
              'quadratic_root': agreement(ell, root * inv_q % ell, 0),
              'continued_fraction': agreement(ell, ca * pow(cb, -1, ell) * inv_q % ell, 0)
              if cb % ell else 1,
              'best_translation_d': envelope(ell, d * inv_q % ell),
              'true_carrier': agreement(ell, 1, 0)}
    prod, inv = 0, 0
    for j in range(ell):
        native = wave(q * j, ell)
        prod += native * wave(d * j, ell) * wave(e * j + m, ell)
        inv += native * (wave(pow(j, -1, ell), ell) if j else 1)
    assert signed['true_carrier'] == ell
    assert wave(0, ell) == 1 and wave(m, ell) == 1
    signed.update(product=prod, inverse=inv)
    return signed


def encode(x):
    return dict(exact=str(x), decimal=round(float(x), 9))


def run_case(p, q, band):
    n = p * q
    xs = [e for e in range(band, 2 * band + 1) if prime(e)]
    d, e, (ca, cb) = features = public_features(n)
    signed, absolute = {}, {}
    for ell in xs:
        assert gcd(n, ell) == 1
        for key, val in calc_arm(n, q, ell, features).items():
            f = Fraction(val, ell)
            signed[key] = signed.get(key, 0) + f
            absolute[key] = absolute.get(key, 0) + abs(f)
    return {'n': n, 'grade_p': p, 'grade_q': q, 'gcd_d_e_sum': [gcd(n, t) for t in [d, e, d+e]],
            'd': d, 'e': e, 'convergent': [ca, cb], 'arms': len(xs), 'addresses': sum(xs),
            'signed': {k: encode(v/len(xs)) for k,v in signed.items()},
            'abs': {k: encode(v/len(xs)) for k,v in absolute.items()}}


def main():
    cases = {'ordinary': [], 'structured': []}
    for i in range(1, 9):
        cases['ordinary'].append((next_prime(2**23 + 7919*i), next_prime(2**25 + 12347*i)))
        p = 2**23 + 65536*i
        while True:
            p = next_prime(p)
            if prime(2*p + 1):
                break
            p += 1
        cases['structured'].append((p, 2*p+1))
    results = {'unit_checks': short_checks(), 'cohorts': {}, 'summary': {}}
    for label, pairs in cases.items():
        for band in [257, 1024]:
            cohort = [run_case(p, q, band) for p,q in pairs]
            if label == 'structured':
                assert all(x['d']+x['e'] == x['grade_q'] for x in cohort)
            rows = {}
            for key in cohort[0]['signed']:
                values = [Fraction(x['signed'][key]['exact']) for x in cohort]
                rows[key] = {'min': round(float(min(values)), 9), 'max': round(float(max(values)), 9),
                             'mean': round(float(mean(values)), 9)}
            name = f'{label}-{band}'
            results['cohorts'][name] = cohort
            results['summary'][name] = rows
    print(json.dumps(results, sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
