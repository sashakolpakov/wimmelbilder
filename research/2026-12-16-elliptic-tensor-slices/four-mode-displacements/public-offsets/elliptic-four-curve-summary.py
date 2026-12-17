"""Stage-attributed scores and exact challenge outcomes. No inferred divisors."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

here=Path(__file__).resolve().parent
sizes={'known':28,'hard':28,'ordinary':96,'balanced-holdout':28,'small':128,'planted':3}


def grade(group):
    path=here/f'elliptic-four-curve-{group}.jsonl'
    rows=list(map(json.loads,path.read_text().splitlines()))
    assert len(rows)==sizes[group] and len({r['n'] for r in rows})==len(rows)
    total=Counter();more=[];counts=Counter();cpus=0
    for r in rows:
        n=int(r['n']);h=set();cpus+=r['cpu_s']
        if 'guard' in r:
            g=int(r['guard'][1])
            assert 1<g<n and n%g==0
            total['guard']+=1
            continue
        assert len(r['values'])==15
        facts=[]
        for ix,labels in r['values'].items():
            for mode,events in labels.items():
                for o,raw in events:
                    g=int(raw)
                    assert n%g==0
                    if 1<g<n:
                        facts.append(dict(axes=ix,probe=mode,offset=o,g=raw,cofactor=str(n//g)))
                        h.add(len(ix));counts[mode]+=1
                    else:
                        total['whole-modulus cells']+=1
        if h:
            total['any']+=1
            for k in h:total['order '+str(k)]+=1
            if h=={4}:total['four only']+=1
            if 4 in h and (h-{4}):total['four and lower']+=1
            more.append(dict(id=r['id'],n=r['n'],orders=sorted(h),factors=facts))
    return dict(inputs=len(rows),total_cpu_s=round(cpus,4),counts=total,
                proper_occurrences=counts,verified=more,sha256=sha256(path.read_bytes()).hexdigest())


if __name__=='__main__':
    results={g:grade(g) for g in sizes}
    (here/'elliptic-four-curve-summary.json').write_text(json.dumps(results,indent=1)+'\n')
    for g,s in results.items():print(g,s['inputs'],s['total_cpu_s'],dict(s['counts']))
