"""Reconstruct the complete successful seed set by CRT, without scanning CF tickets."""

import csv
import json
import math
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path


def prime_powers(n):
    result = []
    p = 2
    while p*p <= n:
        if n % p == 0:
            power = 1
            while n % p == 0:
                n //= p
                power *= p
            result.append((p, power))
        p += 1
    if n > 1:
        result.append((n, n))
    return result


def roots(a, n, factorization):
    local = []
    coefficients = []
    for _, modulus in factorization:
        local.append([r for r in range(modulus) if (r*r-a) % modulus == 0])
        other = n//modulus
        coefficients.append(other * pow(other, -1, modulus))
    return sorted(sum(r*c for r,c in zip(row, coefficients)) % n for row in product(*local))


def floor_convergents(y, n):
    old_p, p, old_q, q = 0, 1, 1, 0
    while n:
        quotient, remainder = divmod(y, n)
        old_p, p = p, quotient*p + old_p
        old_q, q = q, quotient*q + old_q
        yield p, q
        y, n = n, remainder


def main(base):
    challenge = json.loads((base.parent/'finite-census'/'challenge.json').read_bytes())
    challenge.append(json.loads((base.parent/'finite-census'/'two-fields.json').read_bytes())['selected'])
    claimed_histograms = json.loads((base/'histograms.json').read_bytes())
    with (base/'seeds.tsv').open() as handle:
        published = [tuple([row[0], *map(int, row[1:])]) for row in list(csv.reader(handle, delimiter='\t'))[1:]]
    expected, summary = [], []
    for fixture in challenge:
        n = fixture['N']
        factors = prime_powers(n)
        phi = math.prod(m-m//p for p,m in factors)
        assert {(r['b'],r['t']) for r in fixture['records']} == {(b,t) for b in fixture['pool'] for t in fixture['pool'] if b!=t}
        pairs = {}
        for rec in fixture['records']:
            b,t = rec['b'], rec['t']
            rz = roots(b*t,n,factors)
            assert rz == rec['native_roots']
            if rz:
                pairs[b,t] = rz
        k = math.isqrt(n) + 11
        if not k % 2: k += 1
        while math.gcd(k,n)!=1 or k*k%n <= 2 or (k*k%n)%2:
            k += 2
        for witness in [1,k]:
            x = witness*witness % n
            root_set = roots(x,n,factors)
            cases = []
            for (b,t),rz in pairs.items():
                output_count = Counter()
                for z in rz:
                    v = z * pow(b*witness,-1,n) % n
                    y = x*v*v % n
                    quotient, rem = divmod(b*y-t,n)
                    assert rem == 0 and (quotient,b) in floor_convergents(y,n)
                    b_v = b*v % n
                    assert x*b_v*b_v % n == b*t % n
                    cases.append(('seed',n,x,v,b,t,b_v))
                    output_count[rz[0]*pow(b_v,-1,n)%n] += 1
                assert output_count == Counter(root_set)
            assert len({r[3] for r in cases}) == len(cases)
            expected.extend(sorted(cases, key=lambda r:r[3]))
            expected.append(('total',n,x,phi,len(cases),0,0))
            direct = Fraction(len(cases),phi)
            ideal = sum((Fraction(rec['pair_mass']) for rec in fixture['records']), Fraction())
            assert ideal == Fraction(fixture['success_probability'])
            hist = dict(N=n,x=x,units=phi,accepted=len(cases),ordered_pairs=len(pairs),
                        native_roots=root_set,direct_rate=str(direct),ideal_rate=str(ideal),ratio=str(direct/ideal))
            assert hist == claimed_histograms[len(summary)]
            summary.append(hist)
    assert expected == published
    assert len(summary) == len(claimed_histograms) == 10
    print(json.dumps(dict(states=len(summary),fixtures=len(challenge),units=sum(r['units'] for r in summary),
                          retained=sum(r['accepted'] for r in summary),per_state=[(r['N'],r['x'],r['accepted']) for r in summary]),indent=2))

if __name__ == '__main__':
    main(Path(sys.argv[1]))
