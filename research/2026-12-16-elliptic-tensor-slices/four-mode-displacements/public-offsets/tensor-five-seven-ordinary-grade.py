"""Independently verify native matrices, every minor and integer divisor."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path
from time import process_time

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / 'tensor-diagonal-cartier-native-grade.py'))
marks = ('det', 'first_row', 'entry_ideal', 'any_order_ideal', 'any_row', 'any_single',
         'zero_order_ideal', 'zero_row', 'zero_single', 'zero_entry', 'primary', 'with_rows', 'full')


def local_minors(matrix, g, D, p):
    def add(e, f):
        return tuple((a+b) % p for a,b in zip(e, f))
    def mul(e, f):
        a,b = e
        c,d = f
        return ((a*c+D*b*d) % p, (a*d+b*c) % p)
    def det(row, col):
        if not row: return (1,0)
        ans = (0,0)
        for i,j in enumerate(col):
            x = mul(matrix[g*row[0]+j], det(row[1:], col[:i]+col[i+1:]))
            ans = add(ans, x if i%2==0 else tuple(-t for t in x))
        return ans
    orders = {}
    for s in range(1,g+1):
        names = list(combinations(range(g),s))
        orders[str(s)] = [det(i,j)==(0,0) for i in names for j in names]
    rows = [all(v==(0,0) for v in matrix[g*i:g*(i+1)]) for i in range(g)]
    return orders, rows


def report():
    before=process_time()
    key = json.loads((HERE/'tensor-five-seven-ordinary-key.json').read_text())
    source = HERE/'tensor-five-seven-ordinary.jsonl'
    rows=[json.loads(s) for s in source.read_text().splitlines()]
    assert len(rows)==len(key)==12
    answers=[]
    totals={d:Counter() for d in (5,7)}
    costs=Counter(); checked=Counter(); witnesses=Counter()
    bychart={d:[Counter() for _ in range(4)] for d in (5,7)}
    byprofile={d:Counter() for d in (5,7)}
    for r in rows:
        n=r['n']; name=r['name']; p,q=key[name]
        assert p*q==n and all(all(t%i for i in range(2,isqrt(t)+1)) for t in (p,q))
        profile={}; flags={}; win={}; residues={}; plot={}
        for d in (5,7):
            g=(d-1)//2; z=[1]+[0]*(d-1)+[-1]; flags[d]=Counter(); win[d]=[]
            roots=[]; local_cost=0
            for i,(coord,arc) in enumerate(zip(BASE['arcs'](n),r['arcs'],strict=True)):
                assert tuple(arc['chart'])==coord
                s=arc[str(d)]; local_cost+=s['total_cpu']
                native=[]
                for t in (p,q):
                    m,_,h,_=BASE['grade_local'](t,n//t,tuple(z),g,coord)
                    assert m==[tuple(w%t for w in (v+[0,0])[:2]) for v in s['matrix']]
                    uses,rs=local_minors(m,g,coord[0],t)
                    native.append((uses,rs))
                    checked['native_matrices']+=1
                    checked['native_entries']+=len(m)
                    checked['native_minors']+=sum(map(len,uses.values()))
                    if i==0:
                        ranks,_=local_minors(h,g,coord[0],t)
                        roots.append(max([0]+[int(k) for k,v in ranks.items() if not all(v)]))
                def combine(a,b): return (p if a else 1)*(q if b else 1)
                for order,data in s['orders'].items():
                    k1,k2=(record[0][order] for record in native)
                    assert [combine(a,b) for a,b in zip(k1,k2,strict=True)]==data['singles']
                    assert data['ideal']==combine(all(k1),all(k2))
                assert [combine(a,b) for a,b in zip(native[0][1],native[1][1],strict=True)]==s['rows']
                def hit(v):return 1<v<n and n%v==0
                ideals=[x['ideal'] for x in s['orders'].values()]
                singles=[v for x in s['orders'].values() for v in x['singles']]
                facs=sorted({v for v in ideals+singles+s['rows'] if hit(v)})
                witnesses[d]+=len([v for v in ideals+singles+s['rows'] if hit(v)])
                win[d].append(facs)
                f=dict(det=hit(ideals[-1]),first_row=hit(s['rows'][0]),entry_ideal=hit(ideals[0]),
                       any_order_ideal=any(map(hit,ideals)),any_row=any(map(hit,s['rows'])),
                       any_single=any(map(hit,singles)))
                f.update(zero_order_ideal=not i and f['any_order_ideal'],
                         zero_row=not i and f['any_row'],zero_single=not i and f['any_single'],
                         zero_entry=not i and any(map(hit,s['orders']['1']['singles'])))
                f['primary']=f['any_order_ideal'] or f['zero_entry']
                f['with_rows']=f['primary'] or f['any_row']
                f['full']=f['any_order_ideal'] or f['any_row'] or f['any_single']
                bychart[d][i].update(f);flags[d].update(f)
            flags[d]={k:bool(flags[d][k]) for k in marks}
            totals[d].update(flags[d]); costs[d]+=local_cost; plot[d]=local_cost
            profile[d]=roots; residues[d]=[p%d,q%d]
            byprofile[d][(roots[0],roots[1],flags[d]['primary'])]+=1
        answers.append(dict(name=name,n=n,primes=[p,q],residues=residues,ranks=profile,flags=flags,
                            divisors_by_chart=win,cpu_by_model=plot))
    paired={}
    for k in marks:
        labels={'00':'neither','01':'only_degree7','10':'only_degree5','11':'both'}
        cnt=Counter(labels[''.join(str(int(r['flags'][d][k])) for d in (5,7))] for r in answers)
        paired[k]={v:cnt[v] for v in labels.values()}
    result=dict(n=12,hash=sha256(source.read_bytes()).hexdigest(),checked=checked,
                correct_proper_witness_count_including_repeated_coordinates=witnesses,
                cpu=costs,wall=sum(r['wall'] for r in rows),totals=totals,by_chart=bychart,
                primary_definition='any order ideal on any chart, or any individual entry of the zero-chart matrix',
                paired=paired,primary_rank_pairs={d:{str(k):v for k,v in z.items()} for d,z in byprofile.items()},
                rows=answers,grader_cpu=process_time()-before)
    (HERE/'tensor-five-seven-ordinary-grade.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('checked','cpu','totals','paired')},indent=1))
if __name__=='__main__':report()
