"""Separate modulus-only rank constraints from retrospective factor-known grades."""

from collections import Counter
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def cartier_types(prime_degree):
    half = range(1, (prime_degree+1)//2)
    return {r: sum((i*r) % prime_degree in half for i in half)
            for r in range(1, prime_degree)}


def native_unit(exponent, prime_degree, prime):
    if exponent % prime_degree:
        return False
    m = exponent // prime_degree
    while m:
        m, digit = divmod(m, prime)
        if digit*2 >= prime:
            return False
    return True


def grade():
    frozen = [json.loads(line) for line in
              (HERE/'tensor-three-cyclotomic-large.jsonl').read_text().splitlines()]
    assert len(frozen) == len(set(r['n'] for r in frozen)) == 84
    ranks = cartier_types(7)
    rows = []
    for record in frozen:
        modulus = int(record['n'])
        assert modulus % 7
        possibilities = {tuple(sorted((ranks[a], ranks[b])))
                         for a in ranks for b in ranks if a*b % 7 == modulus % 7}
        rows.append(dict(panel=record['panel'], name=record['name'], n=record['n'],
                         possible_ranks=sorted(possibilities),
                         rank_difference_forced=all(a != b for a,b in possibilities),
                         complete_modulus_only_coefficient=False, verified_challenge_split=False))
    # Public pass above is complete before opening the control grading file.
    keys = json.loads((HERE/'bielliptic-horizontal-grading-keys.json').read_text())
    summaries = {}
    for row in rows:
        summary = summaries.setdefault(row['panel'], Counter())
        summary['inputs'] += 1
        summary['forced_by_modulus'] += row['rank_difference_forced']
        if row['panel'] == 'hard':
            continue
        p,q = sorted(map(int,keys[row['n']]))
        n = int(row['n'])
        assert p*q == n
        a,b = ranks[p % 7], ranks[q % 7]
        assert [min(a,b),max(a,b)] in [list(x) for x in row['possible_ranks']]
        row['true_ranks_known_factor_grade'] = [a,b]
        row['zero_chart_split_entries'] = [[i,j] for i in range(1,4) for j in range(1,4)
                                          if native_unit(i*n-j,7,p) != native_unit(i*n-j,7,q)]
        summary['different_known_ranks'] += a != b
        summary['graded_zero_chart_entry'] += bool(row['zero_chart_split_entries'])
        summary['either_graded_register'] += a != b or bool(row['zero_chart_split_entries'])
    output = dict(degree=7,rank_by_residue=ranks,summary=summaries,rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(output,indent=1)+'\n')
    return summaries


if __name__ == '__main__':
    print(grade())
