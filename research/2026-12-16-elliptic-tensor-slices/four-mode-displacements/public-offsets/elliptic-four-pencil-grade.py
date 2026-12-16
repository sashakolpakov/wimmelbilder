"""Verify local quartic/resolvent types after the modulus-only runs."""
from collections import Counter
import json
from math import gcd
from pathlib import Path
import runpy

from flint import fmpz_mod_poly_ctx

here = Path(__file__).resolve().parent
solver = runpy.run_path(str(here/'elliptic-four-pencil-resolvent.py'))
keys = {}
for row in json.loads((here.parent.parent/'cubic-reproducibility-audit/known-rsa/grading-key.json').read_text()):
    p,q = int(row['p']),int(row['q'])
    keys[p*q] = p,q
for name in ('elliptic-large-balanced-key.tsv','tensor-power-rank-repeat-grade.tsv'):
    for line in (here/name).read_text().splitlines():
        _,p,q = line.split()
        keys[int(p)*int(q)] = int(p),int(q)
for row in json.loads((here/'four-elliptic-flattening-constructed-key.json').read_text())['rows']:
    p,q = int(row['p']),int(row['q'])
    keys[p*q] = p,q

result = {}
for panel in ('hard','known','balanced','fresh','constructed'):
    def read(prefix):
        return json.loads((here/f'{prefix}-{panel}.json').read_text())
    primary = read('elliptic-four-pencil')
    second = read('elliptic-four-pencil-resolvent')
    assert primary['input_sha256'] == second['input_sha256']
    assert all(row['tests'] == 54 and not row['global_zero'] and not row['proper']
               and int(row['guard']) == 1 for row in primary['rows'])
    data = dict(inputs=len(second['rows']), all_parameter_unit_tests=sum(r['tests'] for r in primary['rows']),
                tested_sections=3*len(primary['rows']))
    data['witnesses'] = {}
    for arm in ('tensor','hash'):
        counts, root_pairs, notes = Counter(), Counter(), []
        for rec in second['rows']:
            n,row = int(rec['n']),rec[arm]
            counts[row['status']] += 1
            if row['proper']:
                p,q = int(row['proper']),int(row['cofactor'])
                assert gcd(n,p)==p and 1<p<n and p*q==n
            if row['index'] is None:
                continue
            counts['selected'] += 1
            if n not in keys:
                continue
            factors = keys[n]
            assert factors[0]*factors[1]==n
            local = []
            _, f = next((i,poly) for i,poly in solver['quartics'](n,arm) if i==row['index'])
            for r in factors:
                ctx = fmpz_mod_poly_ctx(r)
                F = ctx([int(coef) for coef in f.coeffs()])
                R = ctx(list(map(int,row['resolvent'])))
                x = ctx([0,1])
                roots = (x.pow_mod(r,R)-x).gcd(R).degree()
                degrees = sorted(poly.degree() for poly,e in F.factor()[1] for _ in range(e))
                predicted = {(4,):1, (1,1,2):1, (1,3):0, (2,2):3, (1,1,1,1):3}
                assert predicted[tuple(degrees)] == roots
                local.append(dict(quartic=degrees,resolvent_roots=roots))
            pair = tuple(sorted(v['resolvent_roots'] for v in local))
            assert pair in ((0,1),(1,3))
            root_pairs[str(pair)] += 1
            notes.append(dict(id=rec['id'], local=local))
        data[arm] = dict(statuses=counts, native_root_pairs=root_pairs,
                         cpu_s=round(sum(r[arm]['cpu_s'] for r in second['rows']),4))
        data['witnesses'][arm] = notes
    result[panel] = data
(here/'elliptic-four-pencil-grade.json').write_text(json.dumps(result,indent=1)+'\n')
for k,data in result.items():
    print(k, {name:data[name] for name in ('tensor','hash')})
