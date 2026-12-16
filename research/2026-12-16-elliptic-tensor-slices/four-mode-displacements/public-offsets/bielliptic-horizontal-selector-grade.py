"""Postsolve enumerate every native horizontal incidence and grade its publicly selected sign."""
from collections import Counter,defaultdict
from pathlib import Path
from runpy import run_path
from hashlib import sha256
import csv,json,math
from flint import fmpz

here=Path(__file__).resolve().parent
g=run_path(str(here/'bielliptic-horizontal-grade.py'))
h=g['src'];core=h['src'];kinds=h['kinds'];arms=g['arms']


def main():
    props=sha256((here/'bielliptic-horizontal-selector-protocol.md').read_bytes()).hexdigest()
    keys=json.loads((here/'bielliptic-horizontal-grading-keys.json').read_text())
    totals=defaultdict(Counter);subset_records=[];audit=[];checks=0
    for group in ['holdout','hard','known','matched']:
        data=[json.loads(l) for f in sorted(here.glob(f'bielliptic-horizontal-selector-{group}-*of*.jsonl')) for l in f.read_text().splitlines()]
        raw={r['id']:r for f in here.glob(f'bielliptic-horizontal-{group}-*of*.jsonl') for l in f.read_text().splitlines() if (r:=json.loads(l))}
        assert len(data)==len(raw)==(160 if group=='holdout' else 28)
        for row in data:
            n=int(row['n']);prev=raw[row['id']];new=Counter(inputs=1)
            assert row['protocol_sha']==props and prev['n']==row['n'] and prev['guard']==row['guard'] and not row['guard']
            primes=list(map(int,keys.get(str(n),[])))
            if group=='holdout':
                e1,e2,P,Q=core['models'](n);C=e1[2]
                ys=[];xs=[]
                for r in primes:
                    pp=[g['affine'](m,p,r,s) for m,p,s in zip([e1,e2,e2],[P,*Q],prev['lengths'])]
                    iv=core['batch_units'](fmpz(r),[fmpz(x) for x,y in pp[0]])
                    xs.append([[int(C*z%r) for z in iv]]+[[x for x,y in lane] for lane in pp[1:]])
                    ys.append([[h['F'](x,e2,r) for x in xs[-1][0]]]+[[y*y%r for x,y in lane] for lane in pp[1:]])
            else:e2=core['models'](n)[1]
            for arm,(A,B) in zip(arms,[(0,1),(0,2),(1,2)]):
                re=row[arm];classes=re['classes'];unfiltered=prev[arm]
                assert not re['zero_gcds'] or all(1<int(div)<=n and n%int(div)==0 for _,div in re['zero_gcds'])
                new[arm+'_zero_guards']+=len(re['zero_gcds'])
                new[arm+'_selector_cpu']+=re['selector_cpu']
                assert sum(classes[k]['rows'] for k in ('minus','plus','zero'))==prev['lengths'][A]
                assert classes['minus']['rows']==classes['hash']['rows']
                if arm=='single':
                    assert classes['minus']['rows']==0 and classes['axisminus']['rows']==classes['axishash']['rows']
                for k in kinds:
                    assert [sum(classes[label]['counts'][k][i] for label in ('minus','plus','zero')) for i in range(2)]==unfiltered['counts'][k]
                for label,s in classes.items():
                    prefix=arm+'_'+label
                    new[prefix+'_rows']+=s['rows']
                    new[prefix+'_search_cpu']+=s['cpu']
                    for kind in kinds:
                        w=s['witnesses'][kind]
                        assert bool(w)==bool(s['counts'][kind][0])
                        new[prefix+'_'+kind+'_splits']+=bool(w)
                        new[prefix+'_'+kind+'_proper']+=s['counts'][kind][0]
                        new[prefix+'_'+kind+'_whole']+=s['counts'][kind][1]
                        if w:
                            d=int(w['gcd']);assert 1<d<n and n//d==int(w['cofactor']) and math.gcd(int(w['evaluand']),n)==d
                        subset_records.append(dict(group=group,id=row['id'],arm=arm,selector=label,kind=kind,rows=s['rows'],proper_pairs=s['counts'][kind][0],whole_pairs=s['counts'][kind][1],divisor=w['gcd'] if w else ''))
                if group!='holdout':continue
                L=prev['lengths'][A]
                mnames=['zero','plus','minus']
                sign=[]
                for i in range(L):
                    v=math.prod(int(fmpz(ys[j][A][i]).jacobi(fmpz(primes[j]))) for j in range(2));sign.append(mnames[v])
                order=sorted([i for i in range(L) if sign[i]!='zero'],key=lambda i:sha256(f'bielliptic horizontal Jacobi selector/v1|{n}|{i+2}'.encode()).digest())
                selected={c:{i for i,v in enumerate(sign) if v==c} for c in ['minus','plus','zero']}
                selected['hash']=set(order[:len(selected['minus'])])
                if arm=='single':
                    selected['axisminus']={i for i in range(L) if math.prod(int(fmpz(xs[j][A][i]).jacobi(fmpz(primes[j]))) for j in range(2))==-1}
                    selected['axishash']=set(order[:len(selected['axisminus'])])
                assert all(classes[label]['rows']==len(val) for label,val in selected.items())
                # The data-dependent candidate locations are enumerated via independent field ordinates.
                hits=set()
                for l in (0,1):
                    js=defaultdict(list)
                    for j,v in enumerate(ys[l][B]):js[v].append(j)
                    for i,x in enumerate(ys[l][A]):
                        hits.update((i,j) for j in js.get(x,[]))
                truth=Counter()
                for i,j in sorted(hits):
                    side=[ys[l][A][i]==ys[l][B][j] for l in (0,1)]
                    if sign[i]=='minus':
                        assert sum(side)==1
                        matching=side.index(True);other=1-matching
                        assert int(fmpz(ys[matching][A][i]).jacobi(fmpz(primes[matching])))==1 and int(fmpz(ys[other][A][i]).jacobi(fmpz(primes[other])))==-1
                    root_classes=[]
                    for k,kind in enumerate(kinds):
                        vals=[side[l] if k==0 else h['factor_pair'](xs[l][A][i],xs[l][B][j],e2,primes[l])[k-1]==0 for l in (0,1)]
                        if sum(vals):
                            stat=int(all(vals))
                            for label,indices in selected.items():
                                if i in indices:truth[label,kind,stat]+=1
                            root_classes.append(kind)
                    audit.append(dict(id=row['id'],arm=arm,i=i+2,j=j+2,left_sign=sign[i],field=[str(r) for r,k in zip(primes,side) if k],branches=root_classes))
                for label,s in classes.items():
                    for kind in kinds:
                        assert s['counts'][kind]==[truth[label,kind,0],truth[label,kind,1]]
                checks+=1
            for gname in [group]+(['holdout-'+row['id'].split('-')[1]] if group=='holdout' else []):totals[gname].update(new)
    (here/'bielliptic-horizontal-selector-grade.json').write_text(json.dumps(dict(native_grids=checks,proper_and_global_locations=len(audit),panels=totals),indent=1)+'\n')
    (here/'bielliptic-horizontal-selector-incidences.json').write_text(json.dumps(audit,separators=(',',':'))+'\n')
    with (here/'bielliptic-horizontal-selector-by-input.tsv').open('w') as f:
        w=csv.DictWriter(f,subset_records[0],delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(subset_records)
    print(checks,len(audit),[(arm,label,totals['holdout'][arm+'_'+label+'_ordinate_splits']) for arm in arms for label in ['minus','plus','hash','axisminus','axishash']])
if __name__=='__main__':main()
