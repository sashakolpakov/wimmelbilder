#!/usr/bin/env python3
"""Finite toy witness audit across five explicitly small semiprimes."""
import collections
import json
from pathlib import Path
import time
from relation_study.balanced_field import anchors,make_field,local_witnesses,rank2,verify_witness


def main():
    start=time.perf_counter()
    pairs=((43,47),(53,59),(71,73),(101,113),(149,157))
    groups=[]
    for p,q in pairs:
        n=p*q;anchor=anchors(n,100)
        if 'nodes' not in anchor:
            groups.append({'N':n,'anchor_exit':anchor});continue
        rows=[]
        for seed in range(100,120):
            field=make_field(n,anchor,seed)
            if field['exit']!='field':
                f=field.get('factor')
                if f is not None and not (1<f<n and n%f==0):raise AssertionError('bad factor')
                rows.append({'seed':seed,'exit':field['exit'],'factor':f,
                             'irreducibility_attempts':field.get('irreducibility_attempts',0)})
                continue
            local=local_witnesses(field,1000)
            witnesses=[]
            for w in local['witnesses']:
                current=[tuple(x['row']) for x in witnesses]
                if rank2(current+[tuple(w['row'])])>rank2(current):
                    if not verify_witness(field,w):raise AssertionError('bad witness')
                    witnesses.append(w)
                if len(witnesses)==2:break
            if rank2([tuple(w['row']) for w in witnesses])!=local['local_witness_rank']:
                raise AssertionError('witness rank mismatch')
            rows.append({'seed':seed,'exit':'field','irreducibility_attempts':field['irreducibility_attempts'],
                         'witness_rank':local['local_witness_rank'],'independent_witnesses':witnesses})
        groups.append({'N':n,'oracle_factor_pair':[p,q],'anchor_nodes':anchor['nodes'],
                       'denominators_tested':anchor['denominators_tested'],'h_enumerated':anchor['h_enumerated'],
                       'pair_tests':anchor['pair_tests'],'outcomes':dict(collections.Counter(r['exit'] for r in rows)),
                       'witness_ranks':dict(collections.Counter(r['witness_rank'] for r in rows if r['exit']=='field')),
                       'irreducibility_attempts_all_exits':sum(r['irreducibility_attempts'] for r in rows),'rows':rows})
    result={'groups':groups,'fields_per_input_requested':20,'seconds':time.perf_counter()-start,
            'note':'small fixed selected inputs, first-match anchor enumeration, changed source law, not rate evidence'}
    path=Path('var/local-research/results/relations/balanced-fields-five-inputs.json');path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(result,indent=2)+'\n')
    for g in groups:print(g['N'],g.get('outcomes'),g.get('witness_ranks'),'h',g.get('h_enumerated'))


if __name__=='__main__':main()
