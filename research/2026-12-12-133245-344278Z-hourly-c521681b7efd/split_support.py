from collections import Counter
from itertools import combinations_with_replacement
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
import json
from check import factors, from_factors, min_row, cutoff, primes_through


def units_in_box(t,p,phase):
    low=(4079*t+4095)//4096
    high=4080*t//4096
    start=(low+p-1)//p
    start+=(phase*pow(p,-1,4)-start)%4
    return range(start,high//p+1,4)


def evaluate(p,q):
    n=p*q
    t=n//2
    W=99*t*t//100
    B=t*t//200
    variants={}
    for u in units_in_box(t,p,1):
        for v in units_in_box(t,q,3):
            k=u*v
            w=n*k
            assert W<=w<=W+B and w%4==3 and p*u+q*v<=2*t
            variants.setdefault(k,[]).append((u,v))
    assert variants and t+isqrt(t*t-W)<n
    total=Counter()
    for k,presentations in variants.items():
        u,v=presentations[0]
        kf=factors(u)+factors(v)
        assert len(presentations)<=prod(e+1 for e in kf.values())
        w=n*k
        full=from_factors(kf+Counter([p,q]))
        j,_=min_row(full)
        d=isqrt(j*j-w)
        assert d*d==j*j-w and (j-d)*(j+d)==w and j<=t
        assert 1<gcd(j-d,n)<n
        for a,b in full:
            if cutoff((a,b))<=t:
                assert 1<gcd(a,n)<n and 1<gcd(b,n)<n
                total['all_eligible_pairs']+=1
        total['product_tickets']+=len(presentations)
        total['distinct_moduli']+=1
    return dict(p=p,q=q,prime_square=p==q,**dict(total))


ps=[p for p in primes_through(101000) if p>100000][:7]
rows=[evaluate(p,q) for p,q in combinations_with_replacement(ps,2)]
print(json.dumps(dict(protocol=sha256(Path(__file__).with_name('split-support-supplement.md').read_bytes()).hexdigest(),
                      rows=rows,totals={k:sum(r[k] for r in rows) for k in ('prime_square','product_tickets','distinct_moduli','all_eligible_pairs')}),
                 sort_keys=True,indent=2))
