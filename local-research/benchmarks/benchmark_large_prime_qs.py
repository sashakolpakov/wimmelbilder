#!/usr/bin/env python3
"""Equal candidate budget comparison of smooth and one-large-prime relations."""
import json
import random
import statistics
from pathlib import Path
from benchmark_factor_sum_sieve import next_prime
from relation_study.large_prime_qs import analyze


def main():
    rng=random.Random(441)
    groups=[]
    for low,high in ((1000,3000),(10000,30000),(100000,300000)):
        pairs=[]
        for _ in range(20):
            p=next_prime(rng.randrange(low,high));q=next_prime(int(p*rng.uniform(1.2,1.9)))
            pairs.append((p,q))
        rows=[]
        for p,q in pairs:
            n=p*q
            a=analyze(n,31,31,2000);b=analyze(n,31,1000,2000)
            if a['candidates_tested']!=b['candidates_tested']:raise AssertionError('budget mismatch')
            rows.append({'N':n,'smooth':a,'one_large_prime':b})
        groups.append({'prime_range':[low,high],'cases':len(rows),
                       'median_smooth_relations':statistics.median(r['smooth']['relation_count'] for r in rows),
                       'median_one_large_relations':statistics.median(r['one_large_prime']['relation_count'] for r in rows),
                       'median_smooth_seconds':statistics.median(r['smooth']['seconds_including_sieve_and_all_trials'] for r in rows),
                       'median_one_large_seconds':statistics.median(r['one_large_prime']['seconds_including_sieve_and_all_trials'] for r in rows),
                       'total_full_smooth':sum(r['smooth']['full_smooth'] for r in rows),
                       'total_paired_extra':sum(r['one_large_prime']['paired_relations'] for r in rows),
                       'total_unmatched':sum(r['one_large_prime']['unmatched_partials'] for r in rows),
                       'total_verified_dependencies':sum(r['one_large_prime']['verified_dependencies'] for r in rows),
                       'rows':rows})
    report={'groups':groups,'seed':441,'B':31,'L':1000,'candidates_per_input':2000,
            'note':'toy quadratic sieve; all candidates run even after factors; no number-field or exponent claim'}
    path=Path('var/local-research/results/relations/large-prime-qs.json');path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2)+'\n')
    for g in groups:print(g['prime_range'],'relations',g['median_smooth_relations'],g['median_one_large_relations'],
                          'seconds',round(g['median_smooth_seconds'],5),round(g['median_one_large_seconds'],5),
                          'unmatched',g['total_unmatched'])


if __name__=='__main__':main()
