"""Verify every archived value, timing cap, and a same-seed identity control after sealing."""
from pathlib import Path
from math import gcd
from random import Random
from hashlib import sha256
import json
h=Path(__file__).resolve().parent
def rows(path):return {r['name']:r for r in map(json.loads,(h/path).read_text().splitlines())}
base=rows('tensor-adaptive-holdout.jsonl'); raw=rows('tensor-fixed5-cached-mix.jsonl'); assert len(raw)==4
result=[]
def det(x):return x[0]*x[3]-x[1]*x[2]
for name,v in raw.items():
    n=v['n'];m=[k[0] for k in v['matrix']];tc=round(1e9*(base[name]['chosen']['cpu']+base[name]['select_cpu']))
    assert not base[name]['fixed5']['factors'] and base[name]['chosen']['factors']
    found=[]; identity=[]; scalar=[]; injected=[]; first_only=[]
    for j,k1,k2,cpu in v['steps']:
        rng=Random(f'cached-fixed-five/v1/{n}/{j}'); L=[rng.randrange(n) for _ in range(4)];R=[rng.randrange(n) for _ in range(4)]
        def good(x):return 1<x<n and n%x==0
        assert gcd(n,(L[0]*m[0]+L[1]*m[2])*R[0]+(L[0]*m[1]+L[1]*m[3])*R[2])==k1
        ld=gcd(n,det(L));rd=gcd(n,det(R))
        assert gcd(n,det(m)*ld*rd)==k2
        v1=gcd(n,L[0]*R[0]+L[1]*R[2]);v2=gcd(n,ld*rd)
        assert all(n%d==0 for d in [k1,k2,v1,v2,ld,rd])
        if any(map(good,[k1,k2])): found.append(dict(iteration=j,gcds=[k1,k2],cpu_ns=cpu))
        if any(map(good,[v1,v2])): identity.append(dict(iteration=j,gcds=[v1,v2]))
        if good(gcd(n,L[0])): scalar.append((j,gcd(n,L[0])))
        if good(k2) and good(v2): injected.append(j)
        if good(k1) and not any(map(good,[ld,rd])):first_only.append(j)
    result.append(dict(name=name,n=n,degree=base[name]['chosen']['degree'],adaptive_budget_ns=tc,build_ns=v['build_cpu_ns'],
            all_256_cpu_ns=v['total_cpu_ns'],all_256_within=v['total_cpu_ns']<=tc,first_hit=found[0] if found else None,
            hit_iterations=len(found),first_identity=identity[0] if identity else None,identity_hit_iterations=len(identity),
            first_random_scalar=scalar[0] if scalar else None,det_hits_also_identity=injected,
            first_native_bilinear_clear_mixer=first_only[0] if first_only else None,raw_matrix_det_gcd=gcd(n,det(m))))
out=dict(sealed_raw_sha=sha256((h/'tensor-fixed5-cached-mix.jsonl').read_bytes()).hexdigest(),rows=result)
(h/'tensor-fixed5-cached-mix-grade.json').write_text(json.dumps(out,indent=2)+'\n')
for x in result:print(x['name'],x['n'],x['degree'],x['first_hit'],x['build_ns'],x['all_256_cpu_ns'],x['adaptive_budget_ns'],x['hit_iterations'],x['first_identity'],x['identity_hit_iterations'],x['raw_matrix_det_gcd'])
