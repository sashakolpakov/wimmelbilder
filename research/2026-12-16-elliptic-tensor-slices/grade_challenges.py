"""Rebuild the challenge table by checking every recorded stage against the input integer."""
import csv
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
audit=HERE/'cubic-reproducibility-audit'
obs=HERE/'four-mode-displacements/public-offsets'


def jsonl(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def rank_hits(row):
    hits=[]
    if row.get('guard'):
        hits.append(row['guard'])
    for v in row.values():
        if isinstance(v,dict):
            for g in v.values():
                if isinstance(g,dict):
                    hits.extend(g.get('witnesses',{}))
    return hits


def orbit_hits(row):
    hits=[]
    for arm in row['arms'].values():
        for site in arm['sites']:
            hits.extend(site['guard_proper'])
        for lane in [arm['cross'],*arm['within']]:
            hits.extend(lane['factors'])
    return hits


def boundary_hits(arms):
    hits=[]
    for arm in arms.values():
        for guard in arm['guards']:
            hits.extend([v for _,v in guard])
        lanes=[arm['cross'],*arm['within']] if 'within' in arm else [arm['cross'],arm['self0'],arm['self1']]
        for lane in lanes:
            hits.extend(lane['factors'])
    return hits


def main():
    authentic={}
    for v in json.loads((audit/'known-rsa/grading-key.json').read_text()):
        n=int(v['p'])*int(v['q'])
        assert n not in authentic
        authentic[n]=v['challenge']
    short={int(r['n']):orbit_hits(r) for r in jsonl(obs/'elliptic-hessian-orbit-sealed.jsonl')}
    deep={int(r['n']):boundary_hits(r['arms']) for r in jsonl(obs/'elliptic-hessian-boundary-sealed.jsonl')}
    for row in jsonl(obs/'elliptic-hessian-historical.jsonl'):
        n=int(row['short']['n'])
        assert n not in short
        short[n]=orbit_hits(row['short'])
        deep[n]=boundary_hits(row['deep'])
    results=[]
    for cohort,group,prefix,inputs in [('hard','hard','hard',obs/'user-rsa-28-decimals.tsv'),
                                      ('known','historical','known',audit/'known-rsa/N.tsv')]:
        jet={}
        for row in jsonl(audit/'cm-class-two'/f'zeta-transport-{group}.jsonl'):
            jet[int(row['n'])]=[z for d in row['data'] for z in ([d['guard'][-1]] if d['guard'] else [])+[g for _,g in d['jet_hits']]]
        ranks={int(r['n']):rank_hits(r) for r in jsonl(obs/f'tensor-power-rank-{prefix}.jsonl')}
        sweeps={int(r['n']):rank_hits(r) for r in jsonl(obs/f'tensor-rank-span-{prefix}.jsonl')}
        cross={int(r['n']):r for r in jsonl(obs/f'elliptic-sixth-cross-{prefix}.jsonl')}
        ns={int(s.split()[1]) for s in inputs.read_text().splitlines()}
        assert len(ns)==28 and set(ranks)==set(sweeps)==set(jet)==set(cross)==ns and ns<=set(short) and ns<=set(deep)
        for s in inputs.read_text().splitlines():
            label,raw=s.split();n=int(raw)
            output={'cohort':cohort,'input_id':label,'known_name':authentic[n] if cohort=='known' else '', 'n':n}
            row=cross[n]
            scores=row.get('tests',{})
            extra=[('cross_guard',row.get('guards',[])),
                   ('cross_ratio',[z for pair in scores.get('cross',[]) for z in pair]),
                   ('cross_full_order',scores.get('full_order',[])),
                   ('cross_single_curves',[z for mode in ('quadratic','cubic') for pair in scores.get(mode,[]) for z in pair]),
                   ('cross_scalar',scores.get('scalar',[]))]
            for key,hits in [('rank_prefix',ranks[n]),('rank_sweep',sweeps[n]),('hessian_64',short[n]),('hessian_2048',deep[n]),('jet_256',jet[n])]+extra:
                g={int(v) for v in hits}-{1,n}
                assert all(1<v<n and n%v==0 for v in g)
                output[key]=','.join(map(str,sorted(g))) if g else 'no split'
            results.append(output)
    with (HERE/'challenge-outcomes.tsv').open('w') as out:
        writer=csv.DictWriter(out,fieldnames=list(results[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader();writer.writerows(results)
    print(len(results),'verified input rows')


if __name__=='__main__':
    main()
