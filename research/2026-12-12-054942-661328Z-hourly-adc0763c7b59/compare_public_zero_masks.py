"""Check public-only zero-mask certificates against independently recomputed ideal tags."""
from pathlib import Path
import json
import math
import sys

public, certificates, proved = [json.loads(Path(s).read_bytes()) for s in sys.argv[1:4]]
lookup = {(r['N'],r['ell']):r for r in proved['fields']}
total = mixed = 0
for key,c in zip(public,certificates,strict=True):
    n = key['N']
    assert set(key)=={'N','fields'} and c['N']==n
    assert all(set(f)=={'ell','D','h'} for f in key['fields'])
    for arm, name in enumerate(('powers','odd')):
        state=proved['by_input'][str(n)][('dyadic','odd')[arm]]
        rows=c[name]['certificates'];span={}
        assert len(rows)==state['dimension']-c[name]['rank']
        for row in rows:
            mask=0;support=0;prod=rt=1
            for i in row['words']:
                fi,j=divmod(i,64);f=key['fields'][fi]
                rec=lookup[n,f['ell']]['banks'][arm]
                assert f['h']==rec[0][0]
                h,half,r=rec[j]
                assert r>=0 and not (support >> i & 1)
                support |= 1 << i
                prod*=h[0];rt=rt*r%n
                if arm or j==0: mask ^= 1<<fi
            assert mask==0
            while support and support.bit_length() in span:
                support ^= span[support.bit_length()]
            assert support
            span[support.bit_length()]=support
            s=math.isqrt(prod);assert s*s==prod
            z=rt*pow(s,-1,n)%n
            assert row['z'] in (z,n-z)
            cuts=sorted({math.gcd(n,z-1),math.gcd(n,z+1)}-{1,n})
            assert row['cuts']==cuts
            mixed+=bool(cuts);total+=1
print(json.dumps(dict(independent_public_zero_basis_rows=total,mixed=mixed),indent=2))
