"""Independent class arithmetic and seeded raw-draw replay on the published moduli."""
import hashlib
import json
import math
import random
import sys
from collections import Counter
from pathlib import Path
from sympy import factorint, isprime, jacobi_symbol, sqrt_mod


def canonical(a, b, c):
    while True:
        q=(a-b)//(2*a)
        c,b=c+b*q+a*q*q,b+2*a*q
        if a<=c:
            if a==c and b<0:
                b=-b
            return a,b,c
        a,b,c=c,-b,a


def bezout(a,b):
    if b==0:
        return abs(a),1 if a>=0 else -1,0
    x0,x1,y0,y1=1,0,0,1
    while b:
        q,r=divmod(a,b)
        a,b=b,r
        x0,x1=x1,x0-q*x1
        y0,y1=y1,y0-q*y1
    sign=1 if a>0 else -1
    return abs(a),sign*x0,sign*y0


def compose(f, g, D):
    # In Z[w] where w=(delta+sqrt(D))/2, use (a,w-r)(b,w-s).
    d=D%2
    a,b=f[0],g[0]
    r,s=(f[1]+d)//2,(g[1]+d)//2
    constant=(D-d)//4
    columns=[(a*b,0),(-a*s,a),(-b*r,b),(r*s+constant,d-r-s)]
    h=math.gcd(*(v for col in columns for v in col))
    norm=a*b//(h*h)
    height,horizontal=0,0
    for x,y in columns[1:]:
        height,c1,c2=bezout(height,y//h)
        horizontal=c1*horizontal+c2*(x//h)
    assert height==1 and a*b==norm*h*h
    t=(-horizontal)%norm
    assert all((x//h+y//h*t)%norm==0 for x,y in columns)
    B=2*t-d
    assert (B*B-D)%(4*norm)==0
    return canonical(norm,B,(B*B-D)//(4*norm))


def power(f,e,D,identity):
    u=identity
    for bit in bin(e)[2:]:
        u=compose(u,u,D)
        if bit=='1':
            u=compose(u,f,D)
    return u


def square_times(f,steps,D):
    for _ in range(steps):
        f=compose(f,f,D)
    return f


def roots_prime_power(D,p,e):
    if p==2:
        roots=[0];m=1
        for _ in range(e):
            roots=[v for r in roots for v in (r,r+m) if (v*v-D)%(2*m)==0]
            m*=2
        return roots
    if D%p==0:
        assert D%(p*p)!=0
        return [] if e>1 else [0]
    one=sqrt_mod(D,p)
    if one is None:return []
    r=int(one);m=p
    for _ in range(1,e):
        r+=m*((-(r*r-D)//m)*pow(2*r,-1,p)%p)
        m*=p
    return [r,(-r)%m]


def forms_from_divisors(a,D):
    factors={int(p):int(e) for p,e in factorint(a).items()}
    tau=math.prod(e+1 for e in factors.values())
    factors[2]=factors.get(2,0)+2
    roots=[0];m=1
    for p,e in sorted(factors.items()):
        h=p**e
        new=roots_prime_power(D,p,e)
        roots=[r+m*((z-r)*pow(m,-1,h)%h) for r in roots for z in new]
        m*=h
    mids=sorted({a-((a-b)%(2*a)) for b in roots})
    forms=[]
    for b in mids:
        c=(b*b-D)//(4*a)
        if math.gcd(a,b,c)==1 and canonical(a,b,c)==(a,b,c):
            forms.append((a,b,c))
    return tau,forms


def replay_forms(N,mode,D):
    seed=hashlib.sha256(f'odd-key-prime-twist-dec12-v1|haar|{mode}|{N}'.encode()).digest()
    rng=random.Random(int.from_bytes(seed,'big'))
    A=math.isqrt((-D)//3);k=(A-1).bit_length();counts=Counter();forms=[]
    while len(forms)<12:
        trials=0
        while True:
            trials+=1;counts['raw']+=1
            i=rng.randrange(k+1)
            x=rng.randrange(2**i,2**(i+1));y=rng.randrange(1,2**(k-i)+1)
            a=x*y
            if a>A:
                counts['size_rejected']+=1
                continue
            tau,bank=forms_from_divisors(a,D)
            j=rng.randrange(tau)
            if j<len(bank):
                forms.append((bank[j],trials))
                break
            counts['ticket_rejected']+=1
    return forms,dict(counts)


def helper(N):
    allowed={1:(3,5,7),3:(1,3,5),5:(1,3,7),7:(1,3,5)}
    count=0;cuts=[]
    for l in range(5,N,2):
        if not isprime(l):continue
        count+=1;g=math.gcd(l,N)
        if 1<g<N:cuts.append(g)
        if g==1 and l%8 in allowed[N%8] and jacobi_symbol(l,N)==-1:
            return l,count,cuts


def validate(record):
    N=record['N'];arm=record['arm']
    ell,probe,gcds=helper(N) if arm=='prime' else (2,0,[])
    D=-ell*N if arm=='prime' else -8*N
    if D%4 not in (0,1):D*=4
    assert (ell,probe,gcds,D)==(record['helper'],record['helper_probes'],record['preprocessing'],record['D'])
    identity=(1,D%2,(D%2-D)//4)
    E=math.lcm(*range(1,1001));E//=E & -E
    B=2*abs(D).bit_length()+8
    raw,counts=replay_forms(N,arm,D)
    tally=Counter()
    for (form,trials),observed in zip(raw,record['draws'],strict=True):
        assert (form,trials)==(tuple(observed['form']),observed['proposals'])
        assert canonical(*form)==form and form[1]**2-4*form[0]*form[2]==D
        key=square_times(form,B,D)
        exp=power(form,E,D,identity)
        test=square_times(exp,B,D)
        assert tuple(observed['key'])==key and tuple(observed['identity_test'])==test
        success=test==identity
        assert bool(observed['relation'])==success
        term=();height=0;cuts=[]
        if success:
            tally['relations']+=1
            term=exp
            while exp!=identity:
                term,exp=exp,compose(exp,exp,D)
                height+=1
                assert height<=B
            if term!=identity:
                assert compose(term,term,D)==identity
                a,b,c=term
                if b==0:sides=[a,c]
                elif abs(b)==a:sides=[a,4*c-a]
                else:
                    assert a==c
                    sides=[2*a+b,2*a-b]
                assert all((-D)%u==0 for u in sides)
                cuts=sorted({math.gcd(u,N) for u in sides}-{1,N})
                tally['involutions']+=1
            assert all(N%g==0 and 1<g<N for g in cuts)
        assert tuple(observed['terminal'])==term and observed['e']==height and observed['factors']==cuts
        if cuts:tally['factor_draws']+=1
    return dict(N=N,bits=N.bit_length(),arm=arm,helper=ell,probes=probe,raw=counts,
                draws=len(raw),relations=tally['relations'],nonidentity_terminals=tally['involutions'],
                factor_draws=tally['factor_draws'],input_hit=bool(tally['factor_draws']))


if __name__=='__main__':
    source=Path(sys.argv[1]);fixtures=json.loads((source/'fixtures.json').read_bytes())
    records=json.loads((source/'data.json').read_bytes())
    assert len(set(fixtures))==12 and [n.bit_length() for n in fixtures]==[48]*6+[64]*6
    assert [(r['N'],r['arm']) for r in records]==[(n,arm) for n in fixtures for arm in ('prime','control')]
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=4) as workers:
        results=list(workers.map(validate,records))
    print(json.dumps(results,indent=2))
