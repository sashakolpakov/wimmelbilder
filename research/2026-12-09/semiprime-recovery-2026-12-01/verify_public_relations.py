from collections import Counter
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
import json

base=Path(__file__).resolve().parent/'evidence'
files=['shifted-cf-full-parity-audit-results.json','imaginary_capped_order_bsgs.json']
real,imag=(json.loads((base/path).read_bytes()) for path in files)
record={'input_hashes':{p:sha256((base/p).read_bytes()).hexdigest() for p in files},'runs':[]}
for item,other in zip(real,imag['runs']):
    N=item['N']
    assert N==other['N']
    qs=item['seeds']
    roots={c['seed_indices'][0]:c['root'] for c in other['filtration']['certificates'] if len(c['seed_indices'])==1}
    assert len(roots)==len(qs)
    assert all(root*root%N==qs[i]%N for i,root in roots.items())
    rs=item['rows']
    atoms=item['gcd_free_basis']
    squares=[isqrt(a)**2==a for a in atoms]
    col={}; piv={}; deps=[]
    for i,row in enumerate(rs):
        t=row['t']; rem=abs(t); v=int(t<0)
        for j,a in enumerate(atoms):
            if a>rem:continue
            parity=0
            while rem%a==0:
                rem//=a
                parity^=1
            if parity and not squares[j]:v^=1<<(j+1)
            if rem==1:break
        assert rem==1
        w=1<<i
        while v:
            j=v.bit_length()-1
            if j not in piv:
                piv[j]=(v,w);break
            v0,w0=piv[j];v^=v0;w^=w0
        if not v:deps.append(w)
    assert len(deps)==item['full_kernel']['kernel_relations']
    counts=Counter(); examples=[]
    for w in deps:
        ids=[i for i in range(len(rs)) if (w>>i)&1]
        tprod=prod(rs[i]['t'] for i in ids); exact=isqrt(tprod)
        assert exact*exact==tprod
        modroot=1; tag=0
        for i in ids:
            row=rs[i]; j=row['seed'];tag^=1<<j
            modroot=modroot*roots[j]*row['g']%N
        u=modroot*pow(exact,-1,N)%N
        assert u*u%N==1
        factor=gcd(u-1,N)
        counts[('tagged' if tag else 'tag_zero')+('_factor' if 1<factor<N else '_global')]+=1
        if 1<factor<N and len(examples)<2:
            examples.append({'indices':ids,'tag_mask':tag,'root_of_one':u,'gcd':factor,'cofactor':N//factor})
    row={'N':N,'rank':len(piv),'kernel_dim':len(deps),'counts':dict(counts),'examples':examples}
    record['runs'].append(row)
    print(N,len(piv),len(deps),dict(counts),[(len(e['indices']),e['gcd']) for e in examples])
out=base/'interruption-public-kernel-check.json'
assert record == json.loads(out.read_bytes())
print(sha256(out.read_bytes()).hexdigest())
