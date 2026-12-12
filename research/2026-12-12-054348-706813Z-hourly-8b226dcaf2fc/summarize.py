"""Read the finished panel, count every allocated field, and audit the capped proposal law."""
import argparse
import collections
import json
import math
from pathlib import Path

from sympy import primerange


def summary(rows):
    names = ['prime_direct','uniform_direct','prime_projected','uniform_projected']
    by_input = {}
    states = collections.Counter()
    pairs = {}
    for suffix in ['direct','projected']:
        for outcome in ['relation','factor']:
            pairs[suffix+'_'+outcome] = collections.Counter()
    branches = collections.Counter()
    proposal_info = []
    raw_uniform = 0
    direct_candidate_cuts = []
    for row in rows:
        n, ell = row['N'], row['ell']
        data = by_input.setdefault(n, {name: [0,0,0,0] for name in names})
        choices = {}
        for name in names:
            law, gate = name.split('_')
            value = row[law][gate] if row[law] else None
            rel = bool(value and value['relation'])
            nonidentity = bool(rel and value['height'])
            hit = bool(value and value['cuts'])
            choices[name] = (rel, hit)
            tally = data[name]
            for i,state in enumerate([value is not None,rel,nonidentity,hit]):
                tally[i] += int(state)
            for factor in (value['cuts'] if value else []):
                assert 1<factor<n and n%factor==0
        for suffix in ['direct','projected']:
            for i, outcome in enumerate(['relation','factor']):
                a,b=choices['prime_'+suffix][i],choices['uniform_'+suffix][i]
                pairs[suffix+'_'+outcome][('both' if b else 'prime_only') if a else ('uniform_only' if b else 'neither')] += 1
        aq = row['prime_acquisition']
        for _,state in aq['probes']:
            branches[state] += 1
        raw_uniform += row['uniform_proposals']
        if aq['direct_candidate_gcds']:
            direct_candidate_cuts.append([n,ell,aq['direct_candidate_gcds']])
        u,disc = aq['limit'],row['D']
        population=(u-1)//2
        nsplit=sum(pow(disc % p, (p-1)//2, p)==1 for p in primerange(3,u+1))
        proposal_info.append(dict(N=n,ell=ell,limit=u,eligible=nsplit,odd_candidates=population,
                                  cap_miss_probability=(1-nsplit/population)**256,
                                  probes=len(aq['probes'])))
    aggregates={}
    input_lists={}
    for name in names:
        totals=[sum(vals[name][j] for vals in by_input.values()) for j in range(4)]
        hit=[n for n,vals in by_input.items() if vals[name][3]]
        aggregates[name] = dict(acquired=totals[0],relations=totals[1],nonidentity=totals[2],splits=totals[3],inputs=len(hit))
        input_lists[name]=hit
    return dict(aggregates=aggregates, per_input=by_input, input_lists=input_lists,
                field_contingency=pairs, statuses=branches, raw_uniform=raw_uniform,
                raw_prime=sum(branches.values()), prime_max=max(x['probes'] for x in proposal_info),
                prime_misses=sum(not row['prime'] for row in rows), direct_candidate_cuts=direct_candidate_cuts,
                ideal_expected_misses=sum(x['cap_miss_probability'] for x in proposal_info),
                max_cap_miss=max(x['cap_miss_probability'] for x in proposal_info),
                proposal_info=proposal_info)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('primary',type=Path)
    args=parser.parse_args()
    print(json.dumps(summary(json.loads(args.primary.read_bytes())),indent=2))
