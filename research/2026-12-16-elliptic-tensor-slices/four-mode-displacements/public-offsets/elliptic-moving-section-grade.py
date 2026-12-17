"""Verify all moving-center and moving-exponent receipts, including each lower-order comparison."""
from hashlib import sha256
from math import gcd,isqrt
from pathlib import Path
import json
from itertools import chain

here=Path(__file__).resolve().parent
sources=dict(known=here.parent.parent/'cubic-reproducibility-audit/known-rsa/N.tsv',hard=here/'user-rsa-28-decimals.tsv',
             matched=here/'elliptic-large-balanced.tsv',ordinary=here/'tensor-power-rank-repeat.tsv',
             near=here/'elliptic-four-balanced-structured.tsv',wide=here/'elliptic-four-balanced-power-planted.tsv')


def grade(group,protocol):
    inputs={i:int(n) for i,n in (l.split() for l in sources[group].read_text().splitlines())}
    filename=here/f'elliptic-moving-{protocol}-{group}.jsonl'
    rows=list(map(json.loads,filename.read_text().splitlines()))
    assert len(rows)==len(inputs) and {r['id']:int(r['n']) for r in rows}==inputs
    labels=('sqrt','hash') if protocol=='section' else ('minus','plus')
    results={}
    for i,lane in enumerate(labels):
        hits={category:set() for category in ('full','lower','setup','scalar')}
        numerical={};cpu=0;units=0
        for row in rows:
            n=int(row['n']);label=row['id']
            def record(value,category,tag):
                nonlocal units
                g=int(value)
                assert 1<=g<=n and n%g==0
                if g==n:units+=1
                if 1<g<n:
                    hits[category].add(label)
                    numerical.setdefault(label,[]).append(dict(name=tag,divisor=str(g)))
            if protocol=='section':
                obs=row[lane];cpu+=obs['cpu']
                if lane=='sqrt':assert int(obs['center'])==isqrt(n)
                for g in obs['numerical_setup_gcds']:record(g,'setup','center grid')
                blocks=obs['settings']
                assert [v['offset'] for v in blocks]==[0,-1,1,-2,2,-4,4,-8,8]
            else:
                obs=row['runs'][i]
                assert int(obs['lag'])==(-1 if i==0 else 1)*isqrt(n)
                record(obs['scalar_gcd'],'scalar','matched fifth-power shift')
                blocks=[dict(values=obs['values'],offset=0)]
            for v in blocks:
                assert len(v['values'])==15
                for subset,data in v['values'].items():
                    for name,events in data.items():
                        for j,g in events:
                            assert 0<=j<8
                            record(g,'full' if len(subset)==4 else 'lower',f"{subset}/{name}/c={v['offset']}/j={j}")
        results[lane]={k:sorted(v) for k,v in hits.items()}
        other=hits['lower']|hits['scalar']|hits['setup']
        results[lane].update(four_only=sorted(hits['full']-other),any=sorted(hits['full']|other),
                             whole=units,witnesses=numerical,cpu_s=round(cpu,4) if protocol=='section' else None)
    union=set(results[labels[0]]['any'])|set(results[labels[1]]['any'])
    return dict(inputs=len(rows),receipt_sha256=sha256(filename.read_bytes()).hexdigest(),
                total_cpu_s=round(sum(row['cpu'] for row in rows),4) if protocol=='exponent' else round(sum(v['cpu_s'] for v in results.values()),4),
                union=sorted(union),arms=results)


if __name__=='__main__':
    table={k:{group:grade(group,k) for group in sources if k=='section' or group not in ('near','wide')} for k in ('exponent','section')}
    (here/'elliptic-moving-section-grade.json').write_text(json.dumps(table,indent=1)+'\n')
    for kind,results in table.items():
        for group,r in results.items():
            print(kind,group,r['inputs'],len(r['union']),[[len(q[k]) for k in ('full','lower','setup','scalar','any','four_only')] for q in r['arms'].values()],r['total_cpu_s'])
