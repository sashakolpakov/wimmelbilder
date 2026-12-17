"""Verify native minor ideals, source norms and the comparison with the three-cubic presentation."""
import json,itertools,time
from pathlib import Path
from math import gcd
from runpy import run_path
from flint import nmod_poly
HERE=Path(__file__).resolve().parent; R=run_path(str(HERE/'tensor-four-cyclotomic-grade.py'))
start=time.process_time(); four=R['datafile']('tensor-four-cyclotomic-blind.jsonl'); three=R['datafile']('tensor-three-seventh-control.jsonl')
assert len(three)==len(four)==40
grade=json.loads((HERE/'tensor-four-cyclotomic-grade.json').read_text())
out=[]; checks=0
for a,b,row in zip(four,three,grade['rows']):
    p,q=row['p'],row['q'];n=p*q
    assert n==a['n']==b['n'] and a['name']==b['name']
    found=set()
    for x,y in zip(a['arcs'],b['arcs']):
        D,c0,c1=(x[z] for z in ('D','c0','c1'))
        assert [D,c0,c1]==[y[z] for z in ('D','c0','c1')]
        for r,s in ((p,q),(q,p)):
            elt=lambda v:nmod_poly(v,r)
            mod=elt([-D,0,1]);S=elt([0,1])
            diag=[elt(z) for z in x['diagonal']['matrix']]
            for k in (1,2,3):
                vals=[]
                for i,j in itertools.product(itertools.combinations(range(3),k),repeat=2):
                    m=[[diag[3*ii+jj] for jj in j] for ii in i]
                    if k==1: det=m[0][0]
                    elif k==2: det=m[0][0]*m[1][1]-m[1][0]*m[0][1]
                    else:
                        det=sum((m[0][ii]*(m[1][(ii+1)%3]*m[2][(ii+2)%3]-m[1][(ii+2)%3]*m[2][(ii+1)%3]) for ii in range(3)),elt([]))
                    vals.append(not bool(det%mod))
                z=x['diagonal']['minor_orders'][str(k)]
                assert vals==[v%r==0 for v in z['single']] and all(vals)==(z['ideal']%r==0)
                checks+=len(vals)
            for dat,key,nkey in [(x['conjugate_sources'],'coefficients','norm'),(y,'conjugates','norm')]:
                coords=dat[key][0]
                ef=elt([-1,-2,1,1]); vv=coords+[0]*3 if len(coords)==3 else coords
                norm_values=[int(ef.resultant(elt([vv[j]+h*vv[3+j] for j in range(3)]))) for h in range(4)]
                f=elt([])
                for i,z in enumerate(norm_values):
                    bpoly=elt([1]);den=1
                    for j in range(4):
                        if j!=i:
                            bpoly*=S-j; den=den*(i-j)%r
                    f+=z*pow(den,-1,r)*bpoly
                assert f%mod==elt(dat[nkey])
                checks+=1
            raw=R['grade'](r,s,'triple',D,c0,c1)[0];assert raw==[z%r for z in y['conjugates'][0]]
        for h in [*y['ideals'],y['norm_gcd']]:
            if 1<h<n: assert n%h==0;found.add(h)
    out.append(dict(name=row['name'],n=n,factors=sorted(found),quotient=row['g7']['all_ideals']))
ans=dict(rows=out,quotient=sum(bool(v['quotient']) for v in out),sources=sum(bool(v['factors']) for v in out),quotient_only=sum(bool(v['quotient']) and not v['factors'] for v in out),source_only=sum(not v['quotient'] and bool(v['factors']) for v in out),extra_checks=checks,source_cpu=sum(v['cpu'] for v in three),native_grade_cpu=time.process_time()-start)
(HERE/'tensor-four-cyclotomic-additional-grade.json').write_text(json.dumps(ans,indent=1)+'\n')
print({k:v for k,v in ans.items() if k!='rows'})
