"""Grade the dense controls and emit one row per high-size modulus."""
import csv
from collections import Counter
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
P = ROOT / 'four-mode-displacements/public-offsets'


def load(name):
    return json.loads((P / name).read_text())


def main():
    fixed = load('tensor-seventh-rank-size-grade.json')['rows']
    adaptive = load('tensor-adaptive-prime-section-size.json')
    known_fixed = {(r['panel'],r['name']): r for r in fixed}
    torus = {(r['panel'],r['name']): r for r in map(json.loads,(P/'tensor-selected-quadratic-control.jsonl').read_text().splitlines())}
    large = []
    for r in adaptive:
        key = r['panel'], r['name']
        f = known_fixed[key]
        n, d = int(r['n']), r['degree']
        assert n == int(f['n'])
        assert r['public_rank_opposition'] and r['guard']==1 and pow(n,(d-1)//2,d)==d-1
        assert not (r['coefficient_evaluated'] or f['complete_modulus_only_coefficient'] or f['verified_challenge_split'])
        t = torus[key]
        assert int(t['n']) == n and t['degree']==d and not t['proper_divisors'] and t['gcd_tests']==660
        ranks = ','.join(map(str,f.get('true_ranks_known_factor_grade', [])))
        large.append([*key, n, n.bit_length(), d, r['guard'], 1, int(f['rank_difference_forced']),
                      ranks, 0, 0, t['gcd_tests'], 0])
    assert len(known_fixed)==len(large)==84
    assert Counter(row[0] for row in large)=={'hard':28,'known':28,'matched':28}
    names=['panel','id','N','bits','chosen_degree','source_guard_gcd',
           'chosen_degree_rank_difference_certified','degree7_rank_difference_certified',
           'degree7_known_factor_grade_ranks','large_coefficient_evaluated','proper_divisor_acquired',
           'selected_discriminant_lucas_gcd_tests','lucas_proper_divisor_acquired']
    with (ROOT/'prime-section-challenges.tsv').open('w') as out:
        writer=csv.writer(out,delimiter='\t',lineterminator='\n')
        writer.writerow(names);writer.writerows(large)
    for name, size in [('tensor-five-seven-ordinary-grade.json',12),('tensor-adaptive-holdout-grade.json',16)]:
        small=load(name);rows=small['rows']
        assert len(rows)==size
        for r in rows:
            n=r['n'];p,q=r['primes']
            assert p*q==n
            by=r['methods'] if 'methods' in r else {k:{'divisors_by_chart':v} for k,v in r['divisors_by_chart'].items()}
            for value in by.values():
                for arm in value['divisors_by_chart']:
                    assert all(g in (p,q) and n%g==0 and 1<g<n for g in arm)
    curves=load('tensor-four-cyclotomic-grade.json')
    assert curves['all']['rows']==40 and curves['good']['rows']==33
    assert curves['all']['per_register']['all_ideals']==32 and curves['good']['per_register']['all_ideals']==25
    print('Verified 84 high-input selection and acquisition records, 40 previously selected controls and 28 ordinary holdout rows.')
if __name__=='__main__':
    main()
