"""Check every recorded challenge against the independently audited ideal-census targets."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import json
from math import gcd, isqrt
from pathlib import Path
import sys


def verify(directory):
    old = directory.parent / 'finite-census'
    original = json.loads((old / 'challenge.json').read_bytes())
    original.append(json.loads((old / 'two-fields.json').read_bytes())['selected'])
    expected = {r['N']:r for r in original}
    marks = defaultdict(lambda:defaultdict(list))
    totals = {}
    with (directory / 'seeds.tsv').open() as stream:
        records = csv.reader(stream, delimiter='\t')
        header = next(records)
        assert len(header) == 7
        for kind, *data in records:
            n,x,v,b,t,bv = map(int,data)
            if kind == 'total':
                assert (n,x) not in totals
                totals[n,x] = (v,b)
            else:
                assert kind == 'seed' and 0<v<n and gcd(v,n)==1
                assert bv == b*v%n and x*bv*bv%n == b*t%n
                marks[n,x][b,t].append((v,bv))
    output = []
    for n,ref in expected.items():
        pair_roots = {(p['b'],p['t']):p['native_roots']
                      for p in ref['records'] if p['native_roots']}
        k = next(i for i in range(isqrt(n)+11,n,1) if i%2 and gcd(i,n)==1
                 and (i*i%n)>2 and (i*i%n)%2==0)
        cases = {1,k*k%n}
        assert {x for nn,x in totals if nn==n} == cases
        unit_count = sum(gcd(i,n)==1 for i in range(1,n))
        for x in sorted(cases):
            seeds = marks[n,x]
            assert set(seeds) == set(pair_roots)
            true_roots = {j for j in range(n) if j*j%n==x}
            count = 0
            seen = set()
            for (b,t),records in seeds.items():
                bt_roots = pair_roots[b,t]
                z = min(bt_roots)
                converted = Counter(z*pow(bv,-1,n)%n for _,bv in records)
                assert converted == Counter({r:1 for r in true_roots})
                if x == 1:
                    assert sorted(bv for _,bv in records) == bt_roots
                for v,_ in records:
                    assert v not in seen
                    seen.add(v)
                count += len(records)
            assert totals[n,x] == (unit_count,count)
            rate = Fraction(count,unit_count)
            output.append(dict(N=n,x=x,units=unit_count,accepted=count,
                               ordered_pairs=len(seeds),native_roots=sorted(true_roots),
                               direct_rate=str(rate),ideal_rate=ref['success_probability'],
                               ratio=str(rate/Fraction(ref['success_probability']))))
    return output


if __name__ == '__main__':
    directory = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
    print(json.dumps(verify(directory),indent=2))
