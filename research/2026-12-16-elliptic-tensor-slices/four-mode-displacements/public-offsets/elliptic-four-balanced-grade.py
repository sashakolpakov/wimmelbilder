"""Verify balanced constructions, the direct scalar control and short multiplier clearance."""
from fractions import Fraction
from pathlib import Path
from math import gcd
import json
import runpy
import subprocess
import sys

here=Path(__file__).resolve().parent
m=runpy.run_path(str(here/'elliptic-four-balanced-power.py'))


def best_abs_linear_form(p,q,cap):
    # Best approximations of the second kind, including exact convergent ties.
    a,b=q,p;h0,h1,k0,k1=0,1,1,0
    candidates=[]
    while b:
        c,r=divmod(a,b);h2,k2=c*h1+h0,c*k1+k0
        if k2>cap:
            j=(cap-k0)//k1
            if j>0:candidates.append((h0+j*h1,k0+j*k1))
            break
        candidates.append((h2,k2))
        a,b=b,r;h0,h1=h1,h2;k0,k1=k1,k2
    h,k=min(candidates,key=lambda hk:abs(hk[1]*q-hk[0]*p))
    return dict(a=str(h),b=str(k),bound=str(cap),minimum=str(abs(k*q-h*p)),bits=abs(k*q-h*p).bit_length())


def check():
    results={}
    for name,source in [('near','elliptic-four-balanced-structured'),('wide','elliptic-four-balanced-power-planted')]:
        key={x[0]:tuple(map(int,x[1:3])) for x in (s.split() for s in (here/f'{source}-key.tsv').read_text().splitlines())}
        inputs=[json.loads(v) for v in (here/f'{source}.jsonl').read_text().splitlines()]
        assert len(inputs)==3
        rows=[]
        for row in inputs:
            n=int(row['n']);p,q=key[row['id']]
            assert n==p*q and 6*p<5*q<9*p
            assert p%1848==1 and p%5==4
            assert all(pow(i%p,(p-1)//2,p)==1 for i in range(-9,12) if i)
            if name=='near':assert q==(3*p+7)//2
            else:assert m['multiplier'](n)*q%((p-1)//2)==5
            gp=subprocess.run(['gp','-fq','-s','256M'],input=f'print(isprime({p})," ",isprime({q}));\n',text=True,capture_output=True,check=True)
            assert gp.stdout.strip()=='1 1'
            ops=[(1,row)] if name=='near' else [(int(v['B']),v) for v in row['runs']]
            validation=[]
            for B,values in ops:
                actual=[]
                for indices,subgroup in values['values'].items():
                    for obs,events in subgroup.items():
                        for off,g in events:
                            z=int(g); assert z in (p,q,n)
                            if z!=n:actual.append([indices,obs,off,g])
                scalar=int(values['scalar_gcd']);assert scalar==gcd(pow(2,B*n-5,n)-1,n)
                target=(name=='near' or B!=1)
                if target:
                    assert scalar==p and any(a[:3]==['0123','schlafli',0] for a in actual)
                validation.append(dict(B=str(B),proper=actual,scalar=str(scalar)))
            rows.append(dict(id=row['id'],n=str(n),bits=n.bit_length(),p=str(p),q=str(q),ratio=float(Fraction(q,p)),
                             both_primes='PARI isprime',small_multiplier=best_abs_linear_form(p,q,2**32),runs=validation))
        results[name]=rows
    for name in ('hard','known','random'):
        rows=list(map(json.loads,(here/f'elliptic-four-balanced-power-{name}.jsonl').read_text().splitlines()))
        assert len(rows)==28
        hits=[set(),set()];counts=[0,0];single=[0,0];scalar=[0,0];secs=0
        for row in rows:
            n=int(row['n'])
            for i,r in enumerate(row['runs']):
                assert int(r['B'])==[1,m['multiplier'](n)][i]
                secs+=r['cpu_s']
                for indices,grp in r['values'].items():
                    for _,a in grp.items():
                        counts[i]+=len(a)
                        for j,g in a:
                            z=int(g)
                            assert n%z==0
                            if 1<z<n:
                                hits[i].add(row['id'])
                                if len(indices)==1:single[i]+=1
                gs=int(r['scalar_gcd'])
                assert n%gs==0
                if 1<gs<n:scalar[i]+=1
        results[name]=dict(inputs=len(rows),hits=[len(h) for h in hits],nonunit_counts=counts,scalar_hits=scalar,cpu_s=round(secs,4))
    return results


if __name__=='__main__':
    results=check()
    (here/'elliptic-four-balanced-grade.json').write_text(json.dumps(results,indent=1)+'\n')
    for t in ('near','wide'):
        print(t,[(r['bits'],round(r['ratio'],3),r['small_multiplier']['bits']) for r in results[t]])
    print({k:results[k] for k in ('hard','known','random')})
