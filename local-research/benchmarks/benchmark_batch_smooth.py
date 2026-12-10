#!/usr/bin/env python3
"""Account for setup, product tree, rejected values and verified output records."""
import json
import random
import statistics
from pathlib import Path
from benchmark_factor_sum_sieve import next_prime
from relation_study.batch_smooth import compare


def main():
    rng=random.Random(441);cases=[]
    for _ in range(20):
        p=next_prime(rng.randrange(10000,30000));q=next_prime(int(p*rng.uniform(1.2,1.9)))
        cases.append(p*q)
    results=[]
    for B in (31,97,251):
        rows=[compare(n,B,2000) for n in cases]
        results.append({'B':B,'cases':len(rows),'all_equal':all(r['outputs_exactly_equal'] for r in rows),
                        'median_smooth':statistics.median(r['independent']['smooth'] for r in rows),
                        'median_generation_seconds':statistics.median(r['candidate_generation_seconds'] for r in rows),
                        'median_trial_seconds':statistics.median(r['independent']['seconds_including_setup'] for r in rows),
                        'median_tree_seconds':statistics.median(r['batch_tree']['seconds_including_setup'] for r in rows),
                        'median_tree_gcds':statistics.median(r['batch_tree']['tree_gcd_calls']+r['batch_tree']['strip_gcd_calls'] for r in rows),
                        'median_trial_remainders':statistics.median(r['independent']['remainder_tests'] for r in rows),
                        'rows':rows})
    path=Path('var/local-research/results/relations/batch-smooth.json');path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps({'seed':441,'cases':cases,'results':results},indent=2)+'\n')
    for r in results:print('B',r['B'],'smooth',r['median_smooth'],'sec trial/tree',round(r['median_trial_seconds'],5),round(r['median_tree_seconds'],5),'equal',r['all_equal'])


if __name__=='__main__':main()
