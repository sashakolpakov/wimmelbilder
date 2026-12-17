from hashlib import sha256
import json
from math import gcd
from pathlib import Path
from flint import fmpz_mod_poly_ctx

P=Path(__file__).resolve().parent
src=P/'cubic-schur-planted.json'
row=json.loads(src.read_bytes())
p,q,n=map(int,(row['p'],row['q'],row['n']))
i,j=row['i'],row['j']
assert n==p*q and int(row['target_gcd'])==gcd(n,int(row['raw']))==p
data={}
for r in (p,q):
    ctx=fmpz_mod_poly_ctx(r);x=ctx.gen();mod=x**3-3*x+3
    degree=sorted(f.degree() for f,m in mod.factor()[1] for _ in range(m))
    u=(2+x)*(2-x).inverse_mod(mod)%mod
    # Check each index by directly forming the matrix columns [1,v,v^2].
    def index(k):
        s=pow(u,k,mod);t=s*s%mod
        return (int(s[1])*int(t[2])-int(t[1])*int(s[2]))%r
    power_indices={str(k):str(index(k)) for k in (1,i,j,j-i)}
    s,t=pow(u,i,mod),pow(u,j,mod)
    native_det=(int(s[1])*int(t[2])-int(t[1])*int(s[2]))%r
    beta=int(t[1])*pow(int(s[1]),-1,r)%r if s[1]!=0 else int(t[2])*pow(int(s[2]),-1,r)%r
    alpha=(int(t[0])-beta*int(s[0]))%r
    linear=(t==alpha+beta*s)
    assert linear==(r==p)==(native_det==0)
    excluded_power_ends={}
    for k in (1,i,j,j-i):
        uk=pow(u,k,mod)
        excluded_power_ends[str(k)]=all((uk-target).gcd(mod).degree()==0 for target in (-1,1))
    torus=x*x+135; tv=(2+x)*(2-x).inverse_mod(torus)%torus
    torus_ends={str(k):all(pow(tv,k,torus)!=ctx([v]) for v in (-1,1)) for k in (1,i,j,j-i)}
    if r==p:
        assert all(int(s)!=0 for s in power_indices.values()) and all(excluded_power_ends.values()) and all(torus_ends.values())
    data[str(r)]=dict(splitting_degrees=degree,indices=power_indices,proper_native_collinearity=linear,
                      alpha=str(alpha) if linear else None,beta=str(beta) if linear else None,det=str(native_det),
                      cubic_endpoints_clear=excluded_power_ends,torus_endpoints_clear=torus_ends)
out=dict(source_sha256=sha256(src.read_bytes()).hexdigest(),i=i,j=j,n=str(n),axes=data)
(P/'cubic-schur-planted-grade.json').write_text(json.dumps(out,indent=2)+'\n')
print('verified independently',n.bit_length(),p.bit_length(),i,j)
