#!/usr/bin/env python3
"""Finite conditioned toy audit; never estimates the production source rate."""
import collections
import hashlib
import json
from pathlib import Path
import time
from relation_study.balanced_field import anchors,make_field,local_witnesses,rank2


def main():
    start=time.perf_counter(); n=101*113
    anchor=anchors(n)
    if 'nodes' not in anchor:raise RuntimeError('toy anchors unavailable')
    rows=[]
    for seed in range(100,200):
        field=make_field(n,anchor,seed,max_attempts=1000)
        if field.get('exit')!='field':
            factor=field.get('factor')
            if factor is not None and not (1<factor<n and n%factor==0):
                raise AssertionError('unverified factor')
            rows.append({'seed':seed,'exit':field.get('exit'),'factor':factor,
                         'irreducibility_attempts':field.get('irreducibility_attempts',0)});continue
        local=local_witnesses(field,1000)
        independent=[]
        for witness in local['witnesses']:
            old=[tuple(w['row']) for w in independent]
            if rank2(old+[tuple(witness['row'])])>rank2(old):independent.append(witness)
            if len(independent)==2:break
        coeff=json.dumps(field['F_coefficients'],separators=(',',':')).encode()
        rows.append({'seed':seed,'exit':'field',
                     'irreducibility_attempts':field['irreducibility_attempts'],
                     'field_sha256':hashlib.sha256(coeff).hexdigest(),
                     'local_witness_rank':local['local_witness_rank'],
                     'sign_rows':local['sign_rows'],'good_primes':local['good_primes'],
                     'independent_witnesses':independent})
    successful=[r for r in rows if r['exit']=='field']
    report={'N':n,'anchor_nodes':anchor['nodes'],'fixed_anchor_v':anchor['v'],
            'fields_requested':100,'fields_constructed':len(successful),
            'verified_factor_exits':sum(r.get('factor') is not None for r in rows),
            'rank_counts':dict(collections.Counter(r['local_witness_rank'] for r in successful)),
            'irreducibility_attempts_total':sum(r['irreducibility_attempts'] for r in rows),
            'distinct_field_hashes':len({r['field_sha256'] for r in successful}),
            'anchor_h_enumerated':anchor['h_enumerated'],'anchor_pair_tests':anchor['pair_tests'],
            'rows':rows,'seconds':time.perf_counter()-start,
            'limitations':['toy N below source guard', 'fixed first-match exhaustive anchors',
                'no source-law or relation-rate estimate',
                'rank 2 proves no square relation in each certified field; rank below 2 is inconclusive']}
    path=Path('var/local-research/results/relations/balanced-fields-100.json');path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(report,indent=2)+'\n')
    print('fields',len(successful),'rank counts',report['rank_counts'],'irreducibility attempts',report['irreducibility_attempts_total'],'seconds',round(report['seconds'],3))


if __name__=='__main__':main()
