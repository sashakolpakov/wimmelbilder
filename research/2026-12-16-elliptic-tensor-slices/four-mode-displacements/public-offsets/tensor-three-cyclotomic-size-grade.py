"""Grade high-size class eligibility and the zero chart with disclosed primes."""
from collections import Counter
from math import prod
from pathlib import Path
from runpy import run_path
import json
HERE=Path(__file__).resolve().parent
source=run_path(str(HERE/'bielliptic-prescribed-row.py'))
keys=json.loads((HERE/'bielliptic-horizontal-grading-keys.json').read_text())


def nonzero(r,exponent):
    if exponent%5: return False
    t=exponent//5
    while t:
        t,v=divmod(t,r)
        if 2*v>=r: return False
    return True


rows=[];totals={}
for group in ('known','matched','hard'):
    counts=Counter()
    for name,n in source['inputs'](group)[0]:
        row=dict(name=name,panel=group,n=str(n),n_mod_5=n%5,deep_bare_read=False)
        # At c=0 all coefficients outside multiples of five vanish identically.
        row['zero_chart_det_forced_zero']=n%5 != 1
        row['zero_chart_first_row_forced_zero']=n%5 not in (1,2)
        counts['inputs']+=1
        counts['public_zero_chart_det_skips']+=row['zero_chart_det_forced_zero']
        counts['public_zero_chart_row_skips']+=row['zero_chart_first_row_forced_zero']
        if group!='hard':
            pq=list(map(int,keys[str(n)]))
            assert prod(pq)==n
            ranks=[{1:2,2:1,3:1,4:0}[r%5] for r in pq]
            row['local_ranks']=ranks
            mixed=ranks.count(2)==1
            gd=prod(r for r in pq if not (n%5==1 and nonzero(r,n-1) and nonzero(r,2*n-2)))
            gr=prod(r for r in pq if not any(nonzero(r,n-j) for j in (1,2)))
            row['conditional_mixed_rank']=mixed
            row['graded_zero_determinant_gcd']=str(gd);row['graded_zero_row_gcd']=str(gr)
            counts['mixed_rank']+=mixed;counts['zero_chart_det']+=1<gd<n;counts['zero_chart_first_row']+=1<gr<n
            counts['union_of_graded_conditions']+=mixed or 1<gd<n or 1<gr<n
        rows.append(row)
    totals[group]=counts
print(totals)
(HERE/'tensor-three-cyclotomic-size-grade.json').write_text(json.dumps(dict(totals=totals,rows=rows),indent=1)+'\n')
