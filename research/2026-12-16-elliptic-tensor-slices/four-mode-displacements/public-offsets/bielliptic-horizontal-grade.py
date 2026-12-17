"""Independently grade elliptic ordinates, tangencies and horizontal incidences."""
from collections import Counter,defaultdict
import csv, hashlib,json,math
from pathlib import Path
from runpy import run_path
from time import process_time
from flint import fmpz

here=Path(__file__).resolve().parent
src=run_path(str(here/'bielliptic-horizontal.py'))
kinds=src['kinds']
arms=['coupled','crossed','single']


def affine(model,start,r,depth):
    a,b,c=[fmpz(t)%r for t in model]
    r=fmpz(r)
    x0,y0=[fmpz(t)%r for t in start]
    x,y=x0,y0
    results=[]
    for _ in range(depth):
        top,bottom=((3*x*x+2*a*x+b,2*y) if x==x0 else (y-y0,x-x0))
        if x==x0:assert (y+y0)%r
        slope=top*pow(bottom%r,-1,r)%r
        nx=(slope*slope-a-x-x0)%r
        x,y=nx,(slope*(x-nx)-y)%r
        assert (y*y-((x+a)*x+b)*x-c)%r==0
        results.append((int(x),int(y)))
    return results


def cprod(x,y):
    X=Counter(x);Y=Counter(y)
    return sum(X[k]*Y[k] for k in X.keys()&Y.keys())


def native_counts(L,R,ec,r):
    def F(x):return src['F'](x,ec,r)
    a,b,_=ec
    h=cprod(map(F,L),map(F,R))
    l=cprod(L,R)
    X=Counter(L);Y=Counter(R)
    tangent=sum(X[t]*Y[t] for t in X.keys()&Y.keys() if (3*t*t+2*a*t+b)%r==0)
    return h,l,h-l+tangent


def mix_counts(L,R,ec,primes):
    p,q=primes
    hrows=defaultdict(list)
    for v in zip(*L):hrows[tuple(src['F'](u,ec,r) for u,r in zip(v,primes))].append(v)
    whole=[0]*3
    for t in zip(*R):
        key=tuple(src['F'](u,ec,r) for u,r in zip(t,primes))
        for v in hrows.get(key,[]):
            whole[0]+=1
            whole[1]+=(v==t)
            whole[2]+=all(src['factor_pair'](u,w,ec,r)[1]==0 for u,w,r in zip(v,t,primes))
    total=[native_counts(x,y,ec,r) for x,y,r in zip(L,R,primes)]
    return [[sum(z)-2*h,h] for z,h in zip(zip(*total),whole)]


def main():
    clock=process_time()
    rlist=[json.loads(l) for group in ('hard','holdout','known','matched') for f in sorted(here.glob(f'bielliptic-horizontal-{group}-*of*.jsonl')) for l in f.read_text().splitlines()]
    assert len(rlist)==len({(r['group'],r['n']) for r in rlist})==244
    old={(g,r['id']):r for g in ('holdout','hard','known','matched') for f in here.glob(f'bielliptic-theta-{g}-[0-9].jsonl') for l in f.read_text().splitlines() if (r:=json.loads(l))}
    assert len(old)==244
    key=json.loads((here/'bielliptic-horizontal-grading-keys.json').read_text())
    protocol_hash=hashlib.sha256((here/'bielliptic-horizontal-protocol.md').read_bytes()).hexdigest()
    totals=defaultdict(Counter);outputs=[];checks=0;oldchecks=0;receipts=[];pfirst=0
    for row in rlist:
        assert row['protocol_sha']==protocol_hash
        n=int(row['n']); group=row['group']; oldrow=old[group,row['id']]
        assert row['guard']==oldrow['setup_guard']
        c=Counter(inputs=1);out=dict(group=group,id=row['id'],n=str(n));outdata={}
        primes=tuple(map(int,key.get(str(n),[])))
        counts_by_arm={}
        if row['guard']:
            c['setup_guard']+=1
        else:
            e1,e2,p0,qs=src['src']['models'](n);a,b,C=e1
            assert row['guards']==[oldrow['first_guard'],oldrow['coupled']['second_guard'],oldrow['crossed']['second_guard']]
            assert row['lengths']==[oldrow['first_length'],oldrow['coupled']['second_length'],oldrow['crossed']['second_length']]
            c['trajectory_guard']+=any(g and 1<int(g[-1])<n for g in row['guards'])
            if primes:
                assert len(primes)==2 and math.prod(primes)==n
                points=[[affine(m,s,r,k) for m,s,k in zip([e1,e2,e2],[p0,*qs],row['lengths'])] for r in primes]
                xs=[];ordvalues=[]
                for (left,Q0,Q1),r in zip(points,primes):
                    inv=src['src']['batch_units'](fmpz(r),[fmpz(x) for x,y in left]);v=[int(C*z%r) for z in inv]
                    xs.append([v,[x for x,y in Q0],[x for x,y in Q1]])
                    ordvalues.append([[src['F'](z,e2,r) for z in v], [y*y%r for x,y in Q0],[y*y%r for x,y in Q1]])
                    assert all((src['F'](z,e2,r)*x**3-C*C*y*y)%r==0 for z,(x,y) in zip(v,left))
            for arm,(i1,i2) in zip(arms,[(0,1),(0,2),(1,2)]):
                s=row[arm];flags={k:bool(s['witnesses'][k]) for k in kinds}
                counts_by_arm[arm]=flags
                if arm!='single':
                    assert flags['diagonal']==bool(oldrow[arm]['witness'])
                    oldchecks+=1
                c[arm+'_cpu_including_both']+=sum(row['prep_cpu'][i] for i in (i1,i2))+s['cpu']
                c[arm+'_honly']+=flags['ordinate'] and not flags['diagonal']
                c[arm+'_donly']+=flags['diagonal'] and not flags['ordinate']
                c[arm+'_qonly']+=flags['quadratic'] and not flags['diagonal']
                c[arm+'_opened']+=s['opened']
                if primes:
                    L=[h[i1] for h in xs];R=[h[i2] for h in xs]
                    allcounts=mix_counts(L,R,e2,primes)
                    assert allcounts==[s['counts'][k] for k in kinds],(group,row['id'],arm,allcounts,s['counts'])
                    checks+=1
                for k in kinds:
                    d=s['witnesses'][k];c[arm+'_'+k]+=flags[k]
                    c[arm+'_'+k+'_proper_pairs']+=s['counts'][k][0]
                    c[arm+'_'+k+'_whole_pairs']+=s['counts'][k][1]
                    assert bool(s['counts'][k][0])==flags[k]
                    outdata[arm+'_'+k]=''
                    if not d:continue
                    divisor=int(d['gcd']);assert 1<divisor<n and divisor*int(d['cofactor'])==n
                    u,t=map(int,[d['left'],d['right']]);dif,pol=src['factor_pair'](u,t,e2,n)
                    ords=[src['F'](w,e2,n) for w in [u,t]]
                    assert ords==[int(d['left_ordinate2']),int(d['right_ordinate2'])]
                    val={'ordinate':(ords[0]-ords[1])%n,'diagonal':dif,'quadratic':pol}[k]
                    assert math.gcd(val,n)==divisor and val==int(d['evaluand'])
                    outdata[arm+'_'+k]=str(divisor)
                    if primes:
                        j=primes.index(divisor);aa=d['i']-2;bb=d['j']-2
                        assert u%divisor==L[j][aa] and t%divisor==R[j][bb]
                        assert ords[0]%divisor==ordvalues[j][i1][aa] and ords[1]%divisor==ordvalues[j][i2][bb]
                        if arm!='single' and k=='quadratic':
                            x,y=points[j][0][aa];qt,w=points[j][i2][bb]
                            if y and w:
                                lift=C*y*pow(x*w,-1,divisor)%divisor
                                assert lift*lift%divisor==x and C*y*pow(lift**3,-1,divisor)%divisor==w
                                c[arm+'_quadratic_lifted']+=1
                                if u%divisor!=t%divisor:c[arm+'_quadratic_lifted_offdiagonal']+=1
                                if len(receipts)<8:receipts.append(dict(id=row['id'],arm=arm,gcd=str(divisor),i=d['i'],j=d['j'],x=lift,y=y,W=w,original_t=qt,lifted_t=u%divisor))
            for control in ['crossed','single']:
                for k in kinds:
                    ca=counts_by_arm['coupled'][k];cb=counts_by_arm[control][k]
                    c['coupled_only_vs_'+control+'_'+k]+=ca and not cb
                    c[control+'_only_vs_coupled_'+k]+=cb and not ca
        out.update(outdata);outputs.append(out)
        c['total_cpu']+=row['cpu']
        for g in [group]+(['holdout-'+row['id'].split('-')[1]] if group=='holdout' else []):totals[g].update(c)
    (here/'bielliptic-horizontal-grade.json').write_text(json.dumps(dict(affine_grids=checks,parent_diagonals=oldchecks,panels=totals,lifts=receipts,grade_cpu=process_time()-clock),indent=2)+'\n')
    names=['group','id','n']+[a+'_'+k for a in arms for k in kinds]
    with (here/'bielliptic-horizontal-by-input.tsv').open('w') as f:
        writer=csv.DictWriter(f,names,delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(outputs)
    print(checks,oldchecks,totals['holdout'])


if __name__=='__main__':main()
