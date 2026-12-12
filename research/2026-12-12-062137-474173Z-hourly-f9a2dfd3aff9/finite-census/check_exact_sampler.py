"""Replay the published sampler literally with h=1 and deterministic first orientation."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys
from check_challenge import class_table, native_tag_function


def check(row):
    n, primes = row['N'], row['pool']
    groups = {s:class_table(n,s,primes) for s in (2,6)}
    checked = {s:native_tag_function(n,g) for s,g in groups.items()}
    out = []
    for ref in row['records']:
        b, t, s = ref['b'], ref['t'], ref['s_b']
        g = groups[s]
        B = g['by_prime'][b][0]
        roots = Counter()
        for T in g['by_prime'].get(t,[]):
            target = g['mul'](B,T)
            for C in g['squares'].get(target,[]):
                z = checked[s](C,B,T)
                roots[z] += 1
                roots[n-z] += 1
        assert sorted(roots) == ref['native_roots']
        assert not roots or len(set(roots.values())) == 1
        mass = len(list(roots.elements())) * Fraction(row['orders'][str(s)]['coin']) / (2*g['denominator']*len(primes))
        assert mass == Fraction(ref['pair_mass'])
        out.append(dict(b=b,t=t,roots=dict(roots),raw_mass=str(mass)))
    return dict(N=n,deterministic_orientation='first',rows=out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('arithmetic',type=Path)
    parser.add_argument('endpoints',type=Path)
    parser.add_argument('directory',type=Path)
    args = parser.parse_args()
    sys.path[:0] = [str(args.arithmetic.resolve()),str(args.endpoints.resolve())]
    records = json.loads((args.directory/'challenge.json').read_bytes())
    extra = json.loads((args.directory/'two-fields.json').read_bytes())['selected']
    if extra is not None:
        records.append(extra)
    print(json.dumps([check(row) for row in records],indent=2))
