from collections import Counter
from dataclasses import asdict
from math import gcd
from random import Random
import json
from product import Work, geometric_product, first_odd_divisor, prefix_bit

def multiply(x,y,n,a):
    z,w=x;v,t=y
    return (z*v+w*t*a)%n,(z*t+w*v)%n

def exponent(x,k,n,a):
    v=(1,0)
    for b in bin(k)[2:]:
        v=multiply(v,v,n,a)
        if b=='1':v=multiply(v,x,n,a)
    return v

def literal(n,a,q,x,y,A,K):
    node=multiply(x,exponent(q,A,n,a),n,a)
    acc=(1,0)
    for _ in range(K):
        acc=multiply(acc,(node[0]-y[0],node[1]-y[1]),n,a)
        node=multiply(node,q,n,a)
    return acc

def numerical_rows():
    seed=Random(202612122210)
    moduli=[4,8,9,12,15,25,27,35,49,55,77,125]
    edge=[((1,0),(1,0),(1,0),0,0),((2,1),(1,2),(3,0),1,1),
          ((2,1),(3,0),(2,2),2,2),((1,0),(1,1),(2,1),3,99),
          ((0,0),(1,2),(3,4),0,102),((0,1),(1,0),(1,1),1,84),
          ((3,0),(1,2),(5,5),1,144),((0,2),(0,0),(3,1),12,67),
          ((1,2),(2,3),(1,1),(1<<80)+17,13)]
    for n in moduli:
        for a in [0,1,2,-1]:
            for row in edge:
                assert geometric_product(n,a,*row)==literal(n,a,*row)
    for _ in range(800):
        n=seed.choice(moduli);a=seed.randrange(n)
        q,x,y=[(seed.randrange(n),seed.randrange(n)) for _ in range(3)]
        row=n,a,q,x,y,seed.randrange(100),seed.randrange(200)
        assert geometric_product(*row)==literal(*row)
    def oldmul(x,y,p):
        a,b=x;c,d=y
        return ((a*c-b*d)%p,(a*d+b*c-b*d)%p)
    def transform(x,n):
        # z=(w-1)/2.
        u,v=x; v=(v*((n+1)//2))%n
        return (u-v)%n,v
    overlap=0
    for n in (25,35,49,55,77,125):
        for A in range(4):
            for K in (0,1,9,29):
                q,x,y=((2,3),(5,1),(2,1))
                acc=(1,0);v=x
                for _ in range(A):v=oldmul(v,q,n)
                for _ in range(K):
                    acc=oldmul(acc,(v[0]-y[0],v[1]-y[1]),n)
                    v=oldmul(v,q,n)
                assert transform(acc,n)==geometric_product(n,-3,transform(q,n),transform(x,n),transform(y,n),A,K)
                overlap+=1
    large=[]
    for n,K,A in [(1009*1013,1048575,7),(((1<<61)-1)*((1<<127)-1),65517,(1<<80)+17)]:
        row=n,7,(7,13),(3,4),(19,6),A,K
        work=Work()
        out=geometric_product(*row,work=work)
        assert out==literal(*row)
        large.append(dict(n=n,K=K,result=out,work=asdict(work)))
    try:
        geometric_product(35,3,(1,0),(1,0),(2,0),2,1<<2048)
    except ValueError as e: assert 'exceeds cap' in str(e)
    else: raise AssertionError('missing resource guard')
    return dict(edge=len(edge)*4*len(moduli),random=800,round63_coordinates=overlap,large=large,
                cap_before_allocation=True)

def native_row(p,a,u,v):
    z=(u%p,v%p)
    bar=(u%p,(-v)%p)
    roots=[s for s in range(p) if (s*s-a)%p==0]
    if roots:
        s=roots[0]
        x,y=(u+v*s)%p,(u-v*s)%p
        zero=(x*y)%p==0
    else:zero=z==(0,0)
    total=(1,0)
    hits=[]
    for k in range(1,20,2):
        value=exponent(z,k,p,a)
        total=multiply(total,(value[0]-bar[0],value[1]-bar[1]),p,a)
        norm_zero=(total[0]*total[0]-a*total[1]*total[1])%p==0
        if roots:
            hit=pow(x,k,p)==y or pow(y,k,p)==x
        else:hit=value==bar
        hits.append(hit)
        assert any(hits)==norm_zero
    return next((2*i+1 for i,b in enumerate(hits) if b),21),zero

def thresholds():
    mods={25:(5,),27:(3,),35:(5,7),45:(3,5),55:(5,11),65:(5,13),77:(7,11),
          121:(11,),143:(11,13),175:(5,7),245:(5,7),385:(5,7,11),1001:(7,11,13)}
    rng=Random(202612122210+1)
    outcomes=Counter();firsts=Counter();detail=[];compares=0
    for n,primes in mods.items():
        for panel in range(84):
            a=1
            if panel<80:
                a=rng.randrange(n)
                while gcd(a,n)!=1:a=rng.randrange(n)
                u,v=rng.randrange(n),rng.randrange(n)
            else:
                u,v=[(0,0),(1,0),(0,1),(2,1)][panel-80]
            cohort='random' if panel<80 else 'fixed'
            rows={p:[native_row(p,a,u+c,v) for c in range(4)] for p in primes}
            truths={}
            for h in (1,2,4):
                expected=min(max(t for t,_ in row[:h]) for row in rows.values())
                for t in range(1,20,2):
                    yes=prefix_bit(n,a,[(u,v)],range(h),t)
                    assert yes==(expected<=t)
                    if h==4:truths[t]=yes
                    compares+=1
                firsts[f'{cohort}/h={h}/'+('absent' if expected==21 else str(expected))]+=1
            # The actual binary-search callback performs fresh public product evaluations.
            answer=first_odd_divisor(n,19,lambda t:prefix_bit(n,a,[(u,v)],range(4),t))
            expected=next((t for t in range(1,20,2) if truths[t]),None)
            assert answer==(expected if expected and 1<expected<n and n%expected==0 else None)
            inert=[p for p in primes if pow(a%p,(p-1)//2,p)==p-1]
            target=min(inert) if inert else None
            flags=[]
            if target is None:flags.append('no inert')
            if any(z for row in rows.values() for _,z in row):flags.append('some zero component')
            if answer is not None:
                flags.append('returned target' if answer==target else 'other verified divisor')
            elif expected is None:flags.append('no hit')
            else:flags.append('verification miss')
            for flag in flags:outcomes[cohort+'/'+flag]+=1
            detail.append([n,panel,a,u,v,target,expected,answer])
    from hashlib import sha256
    digest=sha256(json.dumps(detail,separators=(',',':')).encode()).hexdigest()
    return dict(panels=len(detail),odd_prefix_comparisons=compares,outcomes=dict(sorted(outcomes.items())),
                firsts=dict(sorted(firsts.items())),all_panel_sha256=digest)
print(json.dumps(dict(products=numerical_rows(),thresholds=thresholds()),sort_keys=True,indent=2))
