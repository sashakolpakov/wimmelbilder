"""Evaluate public discriminant gates, then quantify their coverage on the original complete incidence census."""
from collections import Counter,defaultdict
from pathlib import Path
from runpy import run_path
from hashlib import sha256
import csv,json,math
from flint import fmpz

here=Path(__file__).resolve().parent
src=run_path(str(here/'bielliptic-horizontal.py'))
core=src['src']
key=sha256((here/'bielliptic-horizontal-discriminant-protocol.md').read_bytes()).hexdigest()
arms=['coupled','crossed','single']


def decisions():
    data={}
    for group in ('holdout','hard','matched','known'):
        for f in sorted(here.glob(f'bielliptic-horizontal-{group}-*of*.jsonl')):
            for l in f.read_text().splitlines():
                row=json.loads(l);n=int(row['n']);mod=fmpz(n)
                e1,e2,P,qs=core['models'](n)
                left=core['abscissas'](n,e1,P,row['depth'],reciprocal=e1[2])[0]
                single=core['abscissas'](n,e2,qs[0],row['depth'])[0]
                signatures=[]
                for v in (left,single):
                    z=[];boundaries=[]
                    for i,t in enumerate(v):
                        d=((e2[0]-3*t)*(e2[0]+t)-4*e2[1])%n
                        j=int(fmpz(d).jacobi(mod));z.append(j)
                        if not j:boundaries.append([i+2,str(math.gcd(d,n))])
                    order=sorted(range(len(v)),key=lambda i:sha256(f'bielliptic horizontal Jacobi selector/v1|{n}|{i+2}'.encode()).digest())
                    m=z.count(-1);hashset=set(order[:m])
                    signatures.append((z,hashset,boundaries))
                data[group,row['id']]=(row,signatures)
    assert len(data)==244
    return data


def main():
    tape=decisions()
    # Labels enter only here, after the entire set of modulus-only actions has been produced.
    census=defaultdict(list)
    for h in json.loads((here/'bielliptic-horizontal-selector-incidences.json').read_text()):
        if 'quadratic' in h['branches']:census[h['id'],h['arm']].append(h)
    totals=defaultdict(Counter);rows=[]
    for (group,label),(row,info) in tape.items():
        c=Counter(inputs=1);n=int(row['n'])
        for arm,si in zip(arms,[0,0,1]):
            z,hashset,boundaries=info[si]
            counts=Counter();hits=set()
            expected=row[arm]['counts']['quadratic']
            assert expected[1]==0
            hs=census[label,arm]
            assert len(hs)==expected[0] if group=='holdout' else not any(expected)
            for h in hs:
                i=h['i']-2;j=z[i];ii=['zero','plus','minus'][j]
                counts[ii]+=1;hits.add(ii)
                if j==-1:
                    assert len(h['field'])==1
                    r=int(h['field'][0]);q=n//r
                    e1,e2,P,qs=core['models'](n)
                    if arm=='single':t=core['abscissas'](n,e2,qs[0],i+1)[0][-1]
                    else:t=core['abscissas'](n,e1,P,i+1,reciprocal=e1[2])[0][-1]
                    v=(e2[0]-3*t)*(e2[0]+t)-4*e2[1]
                    assert fmpz(v).jacobi(fmpz(r))==1 and fmpz(v).jacobi(fmpz(q))==-1
                if i in hashset:counts['hash']+=1;hits.add('hash')
            out=dict(group=group,id=label,arm=arm,n=row['n'],left_rows=len(z),zero_divisors=','.join(v for _,v in boundaries))
            for name,amount in [('minus',z.count(-1)),('plus',z.count(1)),('zero',z.count(0)),('hash',len(hashset))]:
                prefix=arm+'_'+name
                c[prefix+'_rows']+=amount;c[prefix+'_proper']+=counts[name];c[prefix+'_splits']+=name in hits
                out[name+'_rows']=amount;out[name+'_proper']=counts[name]
            c[arm+'_boundary_factors']+=sum(1<int(v)<n for _,v in boundaries)
            rows.append(out)
        for g in [group]+(['holdout-'+label.split('-')[1]] if group=='holdout' else []):totals[g].update(c)
    (here/'bielliptic-horizontal-discriminant-grade.json').write_text(json.dumps(dict(protocol_sha256=key,panels=totals),indent=1)+'\n')
    with (here/'bielliptic-horizontal-discriminant-by-input.tsv').open('w') as f:
        w=csv.DictWriter(f,rows[0],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    print({k:v for k,v in totals['holdout'].items() if k.endswith('splits')})
if __name__=='__main__':main()
