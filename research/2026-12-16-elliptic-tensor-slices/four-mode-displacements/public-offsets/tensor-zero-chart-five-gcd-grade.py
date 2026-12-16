"""Retrospective exact Kummer grading for the five publicly specified integers."""

import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def is_unit(n,r,i,j,d):
    m=(i*n-j)//d
    while m:
        m,digit=divmod(m,r)
        if 2*digit>=r:
            return False
    return True


if __name__=='__main__':
    source=[json.loads(line) for line in (HERE/'tensor-three-cyclotomic-large.jsonl').read_text().splitlines()]
    keys=json.loads((HERE/'bielliptic-horizontal-grading-keys.json').read_text())
    rows=[]
    for item in source:
        name=item['name']; group=item['panel']; n=int(item['n'])
        tests=[]
        for d in (5,7):
            g=(d-1)//2
            for i in range(1,g+1):
                j=i*n%d
                if not (1<=j<=g):
                    continue
                test=dict(degree=d,row=i,column=j,index=str((i*n-j)//d))
                if group!='hard':
                    p,q=map(int,keys[str(n)])
                    assert p*q==n
                    l,r=is_unit(n,p,i,j,d),is_unit(n,q,i,j,d)
                    test['graded_proper_divisor']=str(q if l else p) if l != r else None
                tests.append(test)
        out=dict(panel=group,name=name,n=str(n),tests=tests,deep_coefficient_evaluated=False)
        if group!='hard':
            out['grade_has_proper_divisor']=any(t['graded_proper_divisor'] for t in tests)
        rows.append(out)
    result=dict(rows=rows,
                theoretical_incidence='27079/60480',
                graded_totals={p:sum(r.get('grade_has_proper_divisor',False) for r in rows if r['panel']==p)
                               for p in ('known','matched')})
    print(result['graded_totals'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=1)+'\n')
