#!/usr/bin/env python3
"""Compare a public CRT-constrained sublattice against all points in a fixed span."""
import collections
import json
import random
import statistics
from pathlib import Path
from benchmark_factor_sum_sieve import next_prime
from relation_study.lattice_qs import scan


def main():
    rng=random.Random(441);groups=[]
    for low,high in ((1000,3000),(10000,30000),(100000,300000)):
        rows=[]
        for _ in range(20):
            p=next_prime(rng.randrange(low,high));q=next_prime(int(p*rng.uniform(1.2,1.9)))
            n=p*q
            a=scan(n,31,2000,False);b=scan(n,31,2000,True)
            if b['exit']=='completed' and b['smooth_values']>a['smooth_values']:
                raise AssertionError('conditioned set is not a subset')
            rows.append({'N':n,'full':a,'conditioned':b})
        done=[r for r in rows if r['conditioned']['exit']=='completed']
        groups.append({'prime_range':[low,high],'cases':len(rows),'conditioned_exits':dict(collections.Counter(r['conditioned']['exit'] for r in rows)),
                       'median_full_tested':statistics.median(r['full']['candidates_tested'] for r in done) if done else None,
                       'median_conditioned_tested':statistics.median(r['conditioned']['candidates_tested'] for r in done) if done else None,
                       'median_full_smooth':statistics.median(r['full']['smooth_values'] for r in done) if done else None,
                       'median_conditioned_smooth':statistics.median(r['conditioned']['smooth_values'] for r in done) if done else None,
                       'median_full_seconds':statistics.median(r['full']['seconds_including_setup_and_rejections'] for r in done) if done else None,
                       'median_conditioned_seconds':statistics.median(r['conditioned']['seconds_including_setup_and_rejections'] for r in done) if done else None,
                       'rows':rows})
    report={'seed':441,'B':31,'span':2000,'groups':groups,
            'note':'toy one-dimensional quadratic-sieve congruence conditioning; not the source lattice or an exponent proof'}
    path=Path('var/local-research/results/relations/lattice-qs.json');path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2)+'\n')
    for g in groups:print(g['prime_range'],'tested',g['median_full_tested'],g['median_conditioned_tested'],
                          'smooth',g['median_full_smooth'],g['median_conditioned_smooth'],'exits',g['conditioned_exits'])


if __name__=='__main__':main()
