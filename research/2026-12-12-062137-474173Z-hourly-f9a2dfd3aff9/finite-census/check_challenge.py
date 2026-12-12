"""Exhaust the prospectively registered ordered-prime challenge on four small inputs."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import cache
import json
import math
from pathlib import Path
import sys

from sympy import primerange, sqrt_mod

INPUTS = (1022117, 1827299, 1865641, 1951039)


def class_table(n, s, primes):
    from run_endpoints import setup

    disc, forms, _, mul, inv, squares, h, denominator = setup(n, s)
    by_prime = {}
    for p in primes:
        if pow((-s*n) % p, (p-1)//2, p) == 1:
            by_prime[p] = [j for j, f in enumerate(forms) if f[0] == p]
            assert len(by_prime[p]) == 2 and inv(by_prime[p][0]) == by_prime[p][1]
    return dict(s=s, disc=disc, forms=forms, mul=mul, inv=inv, squares=squares,
                h=h, f=len(squares[0]), denominator=denominator, by_prime=by_prime)


def native_tag_function(n, group):
    from public_zero_masks import root_of_product

    @cache
    def tag(half, b_ideal, t_ideal):
        forms = group['forms']
        a, mid, c = forms[half]
        k = 0
        while math.gcd(a + k*mid + k*k*c, n) != 1:
            k += 1
        rep = (a + k*mid + k*k*c, mid + 2*k*c, c)
        root = root_of_product(rep, [forms[b_ideal], forms[t_ideal]], group['disc'], n)
        return min(root, n-root)
    return tag


def enumerate_pair(n, b, t, group, root_classes, checked):
    mul, inv = group['mul'], group['inv']
    h = group['h']
    halves = group['squares'][h]
    bin_size = None
    count = 0
    for B in group['by_prime'][b]:
        for T in group['by_prime'][t]:
            translators = group['squares'].get(mul(mul(B, T), inv(h)), [])
            assert bool(translators) == bool(root_classes)
            if not translators:
                continue
            assert len(translators) == group['f']
            tags = [[checked(mul(g, C), B, T) for C in translators] for g in halves]
            bin_size = group['f'] // len(root_classes)
            expected = {r:bin_size for r in root_classes}
            for collection in (tags, zip(*tags)):
                for row in collection:
                    assert dict(Counter(row)) == expected
            count += len(halves) * len(translators)
    return count, bin_size


def one_input(args):
    n, main_modules, check_modules = args
    sys.path[:0] = [main_modules, check_modules]
    cutoff = math.isqrt(n)//8
    primes = [p for p in primerange(cutoff+1, 2*cutoff+1)
              if p % 24 == 5 and math.gcd(p, 6*n) == 1]
    groups = {s:class_table(n, s, primes) for s in (2, 6)}
    assert groups[6]['f'] == 2*groups[2]['f']
    group_of = {p:s for s, g in groups.items() for p in g['by_prime']}
    assert len(group_of) == sum(len(g['by_prime']) for g in groups.values()) == len(primes)
    rates = {s:Fraction(g['f'], g['denominator']) for s, g in groups.items()}
    ratios = {s:Fraction(1 if s == 2 else 2, g['denominator']) for s, g in groups.items()}
    gating = {s:min(ratios.values())/v for s,v in ratios.items()}
    assert all(gating[s]*rates[s] == min(rates.values()) for s in groups)
    checkers = {s:native_tag_function(n, g) for s, g in groups.items()}
    records = []
    for b in primes:
        for t in primes:
            if t == b:
                continue
            roots = list(map(int, sqrt_mod(b*t, n, all_roots=True)))
            root_classes = sorted({min(r,n-r) for r in roots})
            assert len(roots) == 2*len(root_classes)
            s = group_of[b]
            tag_count, occupancy = 0, None
            if group_of[t] == s:
                tag_count, occupancy = enumerate_pair(n,b,t,groups[s],root_classes,checkers[s])
            else:
                assert not root_classes
            if roots:
                rate = rates[s]*2*gating[s]/len(primes)
                assert rate == 2*min(rates.values())/len(primes)
            else:
                rate = Fraction(0)
            records.append(dict(b=b,t=t,s_b=s,s_t=group_of[t],native_roots=roots,
                                tags_checked=tag_count,histogram_multiplicity=occupancy,
                                pair_mass=str(rate)))
    groups_out = {s:dict(classes=len(g['forms']),f=g['f'],raw_denominator=g['denominator'],
                         coin=str(gating[s]),h=g['forms'][g['h']]) for s,g in groups.items()}
    total = sum(Fraction(r['pair_mass']) for r in records)
    return dict(N=n,T=cutoff,pool=primes,orders=groups_out,records=records,
                success_probability=str(total))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('arithmetic',type=Path,help='Directory containing original_verifier.py and the two native-root modules')
    parser.add_argument('endpoints',type=Path,help='Directory containing run_endpoints.py')
    parser.add_argument('--workers',type=int,default=1)
    options = parser.parse_args()
    jobs = [(n,str(options.arithmetic.resolve()),str(options.endpoints.resolve())) for n in INPUTS]
    with ProcessPoolExecutor(max_workers=options.workers) as pool:
        print(json.dumps(list(pool.map(one_input,jobs)),indent=2))
