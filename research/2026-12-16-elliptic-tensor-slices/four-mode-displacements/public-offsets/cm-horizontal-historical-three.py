"""Rebuild the frozen eight-curve scan on three supplied historical decimals."""
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from runpy import run_path
from time import perf_counter

HERE = Path(__file__).resolve().parent
REPLAY = run_path(str(HERE / 'cm-horizontal-translation-repeat.py'))


def main():
    inputs = HERE / 'cm-horizontal-historical-three-decimals.tsv'
    protocol = HERE / 'cm-horizontal-historical-three-protocol.md'
    def digest(f):
        return sha256(f.read_bytes()).hexdigest()
    assert digest(inputs) == 'b2274b3ab45d1fd844505be80c1e32973f3880632e5b505a070a0c2eb40618f3'
    assert digest(protocol) == 'bf654a8b93509d0cd8e4cd2bacddf757defebc991d98c354598e26650d4805d4'
    solvers = ['cm-horizontal-historical-three.py', 'cm-horizontal-translation-repeat.py',
               'cm-horizontal-eight-curve-window.py', 'cm_horizontal_registered_traces.py',
               'cm-horizontal-orbit-section.py']
    sources = {f: digest(HERE / f) for f in solvers}
    rows = {}
    receipt = {'protocol_sha256': digest(protocol), 'decimal_sha256': digest(inputs),
               'sources': sources, 'rows': rows}
    for line in inputs.read_text().splitlines():
        label, decimal = line.split()
        n = int(decimal)
        offset, attempt = REPLAY['choose_shift'](n, 0)
        start = perf_counter()
        row = {'n': decimal, 'bit_length': n.bit_length(), 'sha_offset': str(offset),
               'sha_rejections': attempt, 'status': 'complete', 'trials': {}}
        try:
            discr, sections, evaluate = REPLAY['programs'](n)
            row['D'] = discr
            for trial, shift in [('zero', 0), ('sha0', offset)]:
                policies = {}
                for name, (product, terms) in sections.items():
                    policies[name] = [
                        REPLAY['scan'](n, shift+c, product, terms, evaluate)
                        for c in (0, isqrt(n))
                    ]
                row['trials'][trial] = policies
        except REPLAY['NonunitGuard'] as exc:
            g = int(exc.divisor)
            assert g > 1 and n % g == 0
            row['status'] = 'setup gcd'
            row['setup'] = {'stage': exc.name, 'gcd': str(g)}
        except ValueError as exc:
            if str(exc) != 'empty class-number-17 selector':
                raise
            row['status'] = 'no eligible discriminant'
        row['divisors'] = sorted({d for policies in row['trials'].values()
                                  for windows in policies.values() for w in windows for d in w['divisors']}, key=int)
        if row.get('setup') and int(row['setup']['gcd']) < n:
            row['divisors'].append(row['setup']['gcd'])
        for divisor in row['divisors']:
            d = int(divisor)
            assert 1 < d < n and d * (n//d) == n
        row['whole_addresses'] = sum(w['whole'] for s in row['trials'].values() for ws in s.values() for w in ws)
        row['elapsed_s'] = round(perf_counter()-start, 3)
        rows[label] = row
        print(label, row['status'], row.get('D'), row['elapsed_s'], row['divisors'], row['whole_addresses'], flush=True)
        path = HERE / 'cm-horizontal-historical-three.json'
        tmp = path.with_suffix('.json.tmp'); tmp.write_text(json.dumps(receipt, separators=(',', ':'))+'\n')
        tmp.replace(path)


if __name__ == '__main__':
    main()
