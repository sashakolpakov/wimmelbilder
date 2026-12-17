"""Check complete input coverage and independently grade every sealed witness."""
import csv,json,math
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
from runpy import run_path
from flint import fmpz

here=Path(__file__).resolve().parent
two=run_path(str(here/"elliptic-hessian-grade.py"))
local=two["local"]

@lru_cache(None)
def primes(g,q):
    rs=set()
    for v in [g,q]:
        factors=fmpz(v).factor();assert math.prod(int(p)**int(k) for p,k in factors)==v
        assert all(p.is_prime() for p,k in factors);rs.update(int(p) for p,k in factors)
    return rs

def verified(n,m,w,slots,inds,values):
    g,q=int(w['divisor']),int(w['cofactor']);a,b=map(int,values)
    assert 1<g<n and g*q==n and math.gcd(a-b,n)==g
    count=0
    for r in primes(g,q):
        for directions,ix,val in zip(slots,inds,(a,b)):
            reads=[local(n,s,r,m,64)[i] for s,i in zip(directions,ix)]
            assert math.prod(reads)%r==val%r,(n,m,w,r,reads)
            count+=len(reads)
    return count

def main():
    tables={};index=[]
    with (here/"elliptic-hessian-four-inputs.tsv").open() as f:
        expected={(r['cohort'],r['id'],r['n']) for r in csv.DictReader(f,delimiter='\t')}
    rs=[json.loads(l) for g in ('hard','known','other') for l in (here/f"elliptic-hessian-four-{g}.jsonl").read_text().splitlines()]
    assert len(rs)==len(expected)==152
    assert expected=={(r['cohort'],r['id'],r['n']) for r in rs}
    seen=coordinates=0;by_n=[];by_size={};protocols={r['protocol_sha256'] for r in rs};assert len(protocols)==1
    for r in rs:
        n=int(r['n']);row={k:r[k] for k in ['cohort','id','n']};x0=[]
        for budget,s in r['layers'].items():
            name,w=budget.split('/');m=1 if name=='raw' else n*n-1
            gens={int(e[2]) for ev in s['guards'] for e in ev if 1<int(e[2])<n};assert all(n%g==0 for g in gens)
            groups=defaultdict(set);groups['guard']|=gens
            for k,wit in list(s['masks'].items())+list(s['other_pairs'].items()):
                if not wit:continue
                coordinates+=verified(n,m,wit,wit['lanes'],wit['indices'],wit['values']);seen+=1
                groups[f'{int(k).bit_count()}-way' if k.isnumeric() else '2-way'].add(int(wit['divisor']))
            for i,wit in enumerate(s['self_returns']):
                if wit:
                    coordinates+=verified(n,m,wit,[(i,),(i,)],[[x] for x in wit['ix']],wit['values']);seen+=1;groups['self'].add(int(wit['divisor']))
            lower=set().union(*(v for g,v in groups.items() if g!='4-way'));full=groups['4-way']
            arm=dict(lower=bool(lower),four=bool(full),four_only=bool(full) and not lower,union=bool(full or lower),four_cells=math.prod(s['lengths']))
            arm.update({g:bool(groups[g]) for g in ['1-way','2-way','3-way','self','guard']})
            row[budget+'_four']=','.join(map(str,sorted(full)));row[budget+'_other']=','.join(map(str,sorted(lower)))
            row[budget+'_origin_lengths']=','.join(map(str,s['lengths']));x0.append(arm)
            for cohort in ([r['cohort'],f"fresh {r['id'].split('-')[0]}"] if r['cohort']=='fresh balanced' else [r['cohort']]):
                c=tables.setdefault(cohort,{}).setdefault(budget,Counter())
                c.update(arm);c.update(n=1,cpu=s['cpu'],wall=s['wall'])
        coal=r['cohort'];v0=any(t['four'] for t in x0);v1=any(t['lower'] for t in x0)
        for cohort in ([coal,f"fresh {r['id'].split('-')[0]}"] if coal=='fresh balanced' else [coal]):
            c=tables[cohort].setdefault('all',Counter());c.update(n=1,lower=v1,four=v0,four_only=v0 and not v1,union=v0 or v1,
                    cpu=sum(s['cpu'] for s in r['layers'].values())+sum(p['cpu'] for p in r['preparation'].values()),
                    wall=sum(s['wall'] for s in r['layers'].values())+sum(p['wall'] for p in r['preparation'].values()))
        by_n.append(row)
    with (here/'elliptic-hessian-four-by-input.tsv').open('w') as f:
        out=csv.DictWriter(f,list(by_n[0]),delimiter='\t',lineterminator='\n');out.writeheader();out.writerows(by_n)
    d=dict(protocol_sha256=protocols.pop(),exact_witnesses=seen,independent_native_coordinates=coordinates,panels=tables)
    (here/'elliptic-hessian-four-grade.json').write_text(json.dumps(d,indent=2)+'\n')
    print(seen,coordinates);print({k:v['all'] for k,v in tables.items()})

if __name__=="__main__":main()
