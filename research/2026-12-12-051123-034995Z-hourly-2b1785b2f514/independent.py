"""Verify pilot selection, Smith data, all first-half and two-prime word marks."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import sys
from paired_verify import arm_check,gp
from sympy import isprime

def half_roots(N,M,ps,w):
    from sympy import sqrt_mod
    # Integral representative with conjugate prime factors for negative exponents.
    q=1;r=0
    for p,exp in zip(ps,w):
        if not exp:continue
        m=p**(2*abs(exp));roots=list(map(int,sqrt_mod(-M,m,all_roots=True)))
        assert len(roots)==2
        y=next(x for x in roots if ((2*(x%p)<p)==(exp>0)))
        r+=q*((y-r)*pow(q,-1,m)%m);q*=m
    a=math.isqrt(q);assert a*a==q
    # PARI proper reduction recovers a shortest basis vector of the square ideal.
    z=gp([f'B=qfbredsl2(Qfb({q},{-2*r},{(r*r+M)//q}));print(Vec(B[1])[1]);print([{q}*B[2][1,1]-{r}*B[2][2,1],B[2][2,1]])'])
    import ast
    assert z[0]=='1';x,y=ast.literal_eval(z[1]);assert x*x+M*y*y==q
    return x*pow(a,-1,N)%N

def validate(path):
    from sympy import Matrix
    d=json.loads(path.read_bytes());N,M,slots,a=(d[k] for k in ('N','M','slots','analysis'))
    assert len(slots)==20
    prior_primes={3};before_prior=set();past_t=set();cursor=Counter();prev=None
    signed=[];universe=a['prime_columns'];all_factors=set();direct=set()
    for slot in slots:
        u=slot['anchor']['u'];ell=slot['anchor']['recycled_prime'];pre3=1
        if d['mode']=='recycle' and prev:
            options=[l for l,e in prev['factors'] if 3<l<=math.isqrt(N) and math.gcd(l,6*M)==1]
            assert ell==(max(options,key=lambda l:(l in before_prior,l)) if options else None)
        else: assert ell is None
        a0=ell or 1
        while 3*pre3*a0<=math.isqrt(N):pre3*=3
        assert u==a0*pre3
        r=slot['anchor']['r'];t0=slot['anchor']['t0']
        assert 0<=r<u and (r*r+M)%u==0 and min(r%pre3,(-r)%pre3)==r%pre3
        assert not ell or (r+prev['t'])%ell==0
        assert t0==next(t for t in range(r,r+6*u,u) if math.gcd((t*t+M)//u,6)==1)
        records=slot['candidates'];assert [q['j'] for q in records]==list(range(cursor[u,r],cursor[u,r]+8));cursor[u,r]+=8
        opts=[]
        for q in records:
            j=q['j'];t=t0+6*u*j;v=(t*t+M)//u;g=math.gcd(t,N)
            assert (q['t'],q['v'],q['direct_gcd'])==(t,v,g)
            if 1<g<N:direct.add(g)
            if not (1<v<N and math.gcd(v,6*u*M)==1 and t not in past_t):assert 'factors' not in q;continue
            fac=q['factors'];assert math.prod(p**e for p,e in fac)==v;all_factors.update(p for p,e in fac)
            score=[sum(e%2 for p,e in fac if p not in prior_primes),sum(p not in prior_primes for p,e in fac),v,j]
            assert score==q['score'];opts.append(q)
        chosen=min(opts,key=lambda x:x['score']) if opts else None
        assert slot['selected']==(chosen['j'] if chosen else None)
        before_prior=prior_primes.copy();prev=chosen
        if chosen:
            t=chosen['t'];past_t.add(t)
            fac=dict(slot['anchor']['factors']+chosen['factors']);assert math.prod(p**e for p,e in fac.items())==t*t+M
            prior_primes.update(fac)
            expected=[fac.get(p,0)*(1 if 2*(-t%p)<p else -1) for p in universe]
            signed.append(expected)
    assert all(isprime(p) for p in all_factors) and signed==a['rows']
    # PARI computes integer Smith factors from this independently reconstructed matrix.
    rows=';'.join(','.join(map(str,q)) for q in signed)
    import ast
    inv=ast.literal_eval(gp([f'print(Vec(matsnf([{rows}])))'])[0]);assert sorted(abs(v) for v in inv if v)==a['smith']
    halfs=[]
    for h in a['halves']:
        root=half_roots(N,M,universe,h['word']);assert min(root,-root%N)==min(h['root'],-h['root']%N)
        halfs.append(h['mixed'])
    env=dict(N=N,M=M,trial=a['word_result'],trial_acquisition={'labels':a['bank']})
    word=arm_check(env,'trial')
    return dict(file=path.name,selected=len(signed),recycled=sum(s['anchor']['recycled_prime'] is not None for s in slots),
        eligible=sum('factors' in rec for s in slots for rec in s['candidates']),direct=sorted(direct),
        labels=len(a['bank']),prime_columns=len(universe),rank=len(a['smith']),rank2=a['rank2'],smith=a['smith'],
        two_index=a['two_saturation_index'],half_basis=len(halfs),mixed_basis=sum(halfs),word=word)

if __name__=='__main__':
    base=Path(sys.argv[1]);status=json.loads((base/'status.json').read_bytes())
    paths=[base/f"{s['index']}-{s['arm']}.json" for s in status if s['state']=='complete']
    for p in paths:
        row=next(s for s in status if p.name==f"{s['index']}-{s['arm']}.json")
        assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256']
    with ThreadPoolExecutor(max_workers=4) as pool: verified=list(pool.map(validate,paths))
    print(json.dumps(verified,indent=2))
