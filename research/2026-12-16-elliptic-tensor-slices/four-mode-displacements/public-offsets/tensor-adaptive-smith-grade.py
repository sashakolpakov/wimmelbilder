"""Native Gaussian rank over each prime independently checks every integer Smith gcd."""
from pathlib import Path
from hashlib import sha256
from math import gcd
import json
H=Path(__file__).resolve().parent
raw=H/'tensor-adaptive-smith.jsonl';rr=[json.loads(s) for s in raw.read_text().splitlines()]
assert len(rr)==16
prior={r['name']:r for r in map(json.loads,(H/'tensor-adaptive-holdout.jsonl').read_text().splitlines())}
key=json.loads((H/'tensor-adaptive-holdout-key.json').read_text())
def rank(M,p):
    mat=[[v%p for v in row] for row in M];h=len(mat); k=0
    for j in range(h):
        pivot=next((z for z in range(k,h) if mat[z][j]),None)
        if pivot is None:continue
        mat[k],mat[pivot]=mat[pivot],mat[k]
        inv=pow(mat[k][j],-1,p)
        for z in range(k+1,h):
            c=mat[z][j]*inv%p
            mat[z]=[(a-c*b)%p for a,b in zip(mat[z],mat[k])]
        k+=1
    return k
out=[];checks=0
for x in rr:
    n=x['n'];name=x['name']; kv=key[name];p,q=kv if isinstance(kv,list) else (kv['p'],kv['q'])
    assert p*q==n
    row={'name':name,'n':n}
    for fam in ('chosen','fixed5'):
        z=x[fam];c=z['charts'];native=[];keys=set();f=[]; old=prior[name][fam]
        assert z['degree']==old['degree'] and len(c)==4
        for j,t in enumerate(c):
            h=len(t['M']); the_rank=[rank(t['M'],v) for v in (p,q)]
            expect=[(p if i>=the_rank[0] else 1)*(q if i>=the_rank[1] else 1) for i in range(h)]
            assert expect==t['gcds'] and bool(t['rank_factors'])==(the_rank[0]!=the_rank[1])
            assert all(s in (p,q) and n%s==0 for s in t['rank_factors']);checks+=2
            assert t['parameters']==old['charts'][j]['parameters']
            native.append(the_rank); f.append(t['rank_factors']);keys.update(f[-1])
        # Identity negative has every Smith factor equal to 1, computed independently.
        from flint import fmpz_mat
        for h in {len(t['M']) for t in c}:
            I=fmpz_mat([[int(i==j) for j in range(h)] for i in range(h)]); assert I.snf()==I
            assert all(gcd(n,int(I[i,i]))==1 for i in range(h))
        zf=sorted({v for v in c[0]['scalar_entries'] if 1<v<n})
        row[fam]=dict(degree=z['degree'],ranks=native,factors_by_chart=f,rankfactors=sorted(keys),zero_entry=zf,
              combined=sorted(keys|set(zf)),old_random=old['factors'],cpu=sum(t['total_cpu'] for t in c))
    out.append(row)
def count(fam):
    z=[r[fam] for r in out]
    return dict(rank_per_chart=[sum(bool(v['factors_by_chart'][j]) for v in z) for j in range(4)],
      rank=sum(bool(v['rankfactors']) for v in z),zero_entry=sum(bool(v['zero_entry']) for v in z),
      zero_entry_only=sum(bool(v['zero_entry']) and not v['rankfactors'] for v in z),
      rank_plus_zero=sum(bool(v['combined']) for v in z),old_random_profile=sum(bool(v['old_random']) for v in z),
      chart_cpu=sum(v['cpu'] for v in z))
ans={'rows':out,'chosen':count('chosen'),'fixed5':count('fixed5'),'native_ranks_verified':checks,'sealed_sha':sha256(raw.read_bytes()).hexdigest()}
(H/'tensor-adaptive-smith-grade.json').write_text(json.dumps(ans,indent=1)+'\n')
print({k:v for k,v in ans.items() if k!='rows'})
