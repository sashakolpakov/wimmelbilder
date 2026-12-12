from hashlib import sha256
import json
from math import isqrt, prod
from pathlib import Path
import sys


def weighted_phase(u, v):
    value = 2 * u - 3 * v
    phase = (u * u + u * v + 3 * v) % 4
    return ((value, 0), (0, value), (-value, 0), (0, -value))[phase]


def sum_terms(points):
    real = imag = 0
    for u, v in points:
        a, b = weighted_phase(u, v)
        real += a
        imag += b
    return real, imag


def triangle_checks():
    cap_count = site_count = 0
    for b, a in [(1, 1), (2, 3), (5, 2)]:
        for ceiling in range(10, 40):
            for su, sv in [(1, 1), (2, 3)]:
                points = [(u, v) for u in range(1, ceiling//b + 1, su)
                          for v in range(1, (ceiling-b*u)//a + 1, sv)]
                top = max(u*v for u, v in points)
                for target in range(1, top+2):
                    cap = [(u, v) for u, v in points if u*v >= target]
                    levels = len({u*v for u, v in cap})
                    if levels:
                        residues = {(((u-1)//su) % (2*levels), ((v-1)//sv) % (2*levels))
                                    for u, v in cap}
                        assert len(residues) == len(cap)
                    seen = sum_terms((u, v) for u, v in cap if u*v == target)
                    factors = {pt for d in range(1, isqrt(target)+1)
                               if target%d == 0 for pt in ((d, target//d), (target//d, d))}
                    expected = sum_terms((u,v) for u,v in factors if
                                         (u-1)%su == 0 and (v-1)%sv == 0 and b*u+a*v <= ceiling)
                    assert seen == expected
                    cap_count += 1
                    site_count += len(cap)
    return dict(caps=cap_count, cap_sites=site_count)


def native(data):
    p = (1<<255)-19
    q = (1<<256)-(1<<32)-977
    n = p*q
    assert n == data['n']
    divisors = [1]
    for f in data['base_primes']:
        divisors += [d*f for d in divisors]
    D = prod(data['base_primes'])
    assert D == data['D']
    rows = []
    for ell in sorted({r['ell'] for r in data['rows']}):
        F, m, g = min((ell*m*g + (D//m)*(n//g),m,g)
                      for m in divisors for g in [1,p,q,n])
        a = m*ell
        b = D//m
        assert g in (p,q) and b*(n//g)+a*g == F
        u = F//(2*b)
        u -= (u-1) % 2
        lo = n//u + 1
        lo += (1-lo) % 2
        hi = (F-b*u)//a
        count = (hi-lo)//2 + 1
        assert count > 0 and u*lo > n and b*u + a*(lo+2*(count-1)) <= F
        rows.append(dict(ell=ell, upper_product_lower_bound=count,
                         lower_bound_bits=count.bit_length(), horizontal_coordinate=u))
    return rows


if __name__ == '__main__':
    p = Path(sys.argv[1])
    payload = dict(triangles=triangle_checks(), native_rows=native(json.loads(p.read_text())),
                   prior_data_sha256=sha256(p.read_bytes()).hexdigest())
    print(json.dumps(payload, sort_keys=True, indent=2))
