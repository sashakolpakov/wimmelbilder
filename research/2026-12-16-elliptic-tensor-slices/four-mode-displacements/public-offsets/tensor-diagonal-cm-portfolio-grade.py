"""Verify both CM scalars and all accepted budgeted restarts over independent native fields."""
from collections import Counter
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path
from statistics import median
import json

HERE=Path(__file__).resolve().parent
native=run_path(str(HERE/'tensor-diagonal-cartier-native-grade.py'))
audit=run_path(str(HERE/'tensor-diagonal-fast-native-grade.py'))['grade']
public=run_path(str(HERE/'tensor-diagonal-cm-portfolio.py'))


def numerical(record):
    return {k:v for k,v in record.items() if k!='cpu' and k!='first_row_gcd'}


def source(stem):
    return {r['name']:r for line in (HERE/(stem+'.jsonl')).read_text().splitlines() if (r:=json.loads(line))}


def grade(panel):
    rows=source('tensor-diagonal-cm-portfolio-'+panel)
    most=source('tensor-three-cyclotomic-mixed' if panel=='mixed' else 'tensor-diagonal-fast-repeat-three')
    src=source('tensor-diagonal-fast-repeat-bielliptic') if panel=='repeat' else {}
    keys=json.loads((HERE/('tensor-three-cyclotomic-keys.json' if panel=='mixed' else 'tensor-diagonal-cartier-repeat-keys.json')).read_text())
    assert rows.keys()==keys.keys()==most.keys()
    native_count=Counter(); stats=Counter(); times=Counter(); outcomes={}; counts=[]
    for name,row in rows.items():
        n=row['n'];pq=keys[name]; assert pq[0]*pq[1]==n
        seen=dict(simple_det=False,simple_row=False,j0=False,j1728=False,fixed=False,clock=False)
        n_accepted=0; clock=0
        coords=native['arcs'](n)
        for i,r in enumerate(row['arcs']+row['extra']):
            c=tuple(r['coords'])
            if i<4:
                assert c==coords[i] and numerical(r['simple'])==numerical(most[name]['arcs'][i]['diagonal'])
                mat=r['simple']['matrix']
                seen['simple_det']|=1<r['simple']['gcd']<n
                seen['simple_row']|=1<gcd(n,*mat[0],*mat[1])<n
                times['simple']+=r['simple']['cpu']
                if src:
                    assert numerical(r['j0'])==numerical(src[name]['arcs'][i]['elliptic_quotient'])
            else:
                assert c==public['coordinates'](n,'cm_portfolio/extra',i-4)
            assert r['cumulative_scalar_cpu']>=clock
            clock=r['cumulative_scalar_cpu']
            accepted=clock<=row['budget']
            n_accepted+=accepted
            proper=False
            for model in ('j0','j1728'):
                info=r[model]
                audit(n,pq,public['models'][model],1,c,info,native_count)
                yes=1<info['gcd']<n
                proper|=yes
                if i<4:
                    seen[model]|=yes
                    times[model]+=info['cpu']
            if i<4:
                seen['fixed']|=proper
            if accepted:
                seen['clock']|=proper
        assert abs(row['budget']-sum(v['simple']['cpu'] for v in row['arcs']))<1e-8
        assert row['scalar_spent']>=row['budget'] or not row['extra']
        seen['simple_any']=seen['simple_det'] or seen['simple_row']
        for key,value in seen.items():
            stats[key]+=value
        for comparator in ('fixed','clock'):
            for mode in ('simple_det','simple_any'):
                stats[mode+'__'+comparator+'_both']+=seen[mode] and seen[comparator]
                stats[mode+'__'+comparator+'_tensor_only']+=seen[mode] and not seen[comparator]
                stats[mode+'__'+comparator+'_scalar_only']+=not seen[mode] and seen[comparator]
        stats['first_four_arcs']+=4
        stats['charged_scalar_arcs']+=n_accepted
        stats['extra_arcs_actually_computed']+=len(row['extra'])
        counts.append(n_accepted)
        times['fixed_scalar']+=row['arcs'][-1]['cumulative_scalar_cpu']
        times['all_scalar_including_overrun']+=row['scalar_spent']
        outcomes[name]=dict(n=n,completed_scalar_arcs=n_accepted,score=seen)
    return dict(inputs=len(rows),totals=stats,native_checks=native_count,cpu_seconds=times,
                completed_per_input=[min(counts),median(counts),max(counts)],rows=outcomes)


if __name__=='__main__':
    grades={panel:grade(panel) for panel in ('mixed','repeat')}
    cases={k:{r['n'] for r in v['rows'].values()} for k,v in grades.items()}
    distinct=len(cases['mixed']|cases['repeat'])
    overlapping=sorted(cases['mixed']&cases['repeat'])
    assert distinct==92 and overlapping==[9797,10403,10807]
    for record in grades.values():
        record['distinct_moduli_across_panels']=distinct
        record['cross_panel_overlap']=overlapping
    (HERE/'tensor-diagonal-cm-portfolio-grade.json').write_text(json.dumps(grades,indent=1)+'\n')
    for panel,g in grades.items():
        print(panel,g['totals'],g['native_checks'],g['cpu_seconds'],g['completed_per_input'])
