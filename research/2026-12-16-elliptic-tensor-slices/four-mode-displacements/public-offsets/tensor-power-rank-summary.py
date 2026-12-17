from pathlib import Path
from math import gcd
import json

here=Path(__file__).resolve().parent


def read(file):
    return list(map(json.loads,(here/file).read_text().splitlines()))


def aggregate(rows,kind):
    hits = set()
    comparator = set()
    tensor = set()
    tests=0
    zeros=0
    for row in rows:
        n=int(row['n'])
        for k in ('guard',):
            if k in row:
                factor=int(row[k])
                assert 1<factor<n and n%factor==0
                hits.add(row['id'])
        for category,v in row.get(kind,{}).items():
            tests+=v['tests']
            zeros+=v['global_zeros']
            for fac in v['witnesses']:
                f=int(fac)
                assert 1<f<n and n%f==0
                hits.add(row['id'])
                (comparator if 'single' in category else tensor).add(row['id'])
    return dict(inputs=len(rows),tests=tests,global_zeros=zeros,hits=len(hits),single=len(comparator),
                tensor=len(tensor),tensor_only=sorted(tensor-comparator))


result={}
for panel in ('hard','known','ladder','structured'):
    rows=read('tensor-power-rank-'+panel+'.jsonl')
    for label,bucket in [('all',rows)] + ([(k,[r for r in rows if r['id'].split('-')[0]==k]) for k in ('b12','b16','b24','b64','b256','b512')] if panel=='ladder' else []):
        assert len(bucket)==({'known':28,'hard':28,'structured':3,'ladder':96}[panel] if label=='all' else 16)
        sliced=[{**r,'early':{k:v for k,v in r.get('groups',{}).items() if k.startswith('interior')},'final':{k:v for k,v in r.get('groups',{}).items() if k.startswith('endpoint')}} for r in bucket]
        result[f'prefix {panel} {label}']={**{k:aggregate(sliced,k) for k in ('groups','early','final')},'cpu_s':round(sum(r['cpu_s'] for r in bucket),3)}
for panel in ('hard','known','repeat'):
    rows=read('tensor-rank-span-'+panel+'.jsonl')
    for label,bucket in [('all',rows)] + ([(k,[r for r in rows if r['id'].split('-')[0]==k]) for k in ('b12','b16','b24','b64','b256','b512')] if panel=='repeat' else []):
        assert len(bucket)==({'known':28,'hard':28,'repeat':96}[panel] if label=='all' else 16)
        result[f'sweep {panel} {label}']={**{k:aggregate(bucket,k) for k in ('native','control')},'cpu_s':round(sum(r['cpu_s'] for r in bucket),3)}
(here/'tensor-power-rank-summary.json').write_text(json.dumps(result,indent=1)+'\n')
for k,v in result.items():
    a=v.get('groups',v.get('native')); b=v.get('control',v.get('final'))
    print(k,a['tests'],a['hits'],len(a['tensor_only']),b['hits'],v['cpu_s'])
