"""Independent seeded trials, ideal-lattice powers, terminal gcds, and paired totals."""
import hashlib
import json
import math
import random
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from sympy import isprime, jacobi_symbol
from original_verifier import forms_from_divisors, power, square_times, compose

root=Path(__file__).resolve().parent
E=math.lcm(*range(1,1001))
E//=E & -E


def single(N,ell,j,field):
    D=field['D']
    assert D==(-ell*N if -ell*N%4==1 else -4*ell*N)
    seed=(f'odd-key-prime-twist-dec12-v1|haar|prime|{N}' if j==0
          else f'odd-key-spread-twelve-v1|haar|{N}|{ell}')
    rng=random.Random(int.from_bytes(hashlib.sha256(seed.encode()).digest(),'big'))
    A=math.isqrt(-D//3);k=(A-1).bit_length()
    count=0
    while True:
        count+=1;i=rng.randrange(k+1)
        u=rng.randrange(1<<i,2<<i);v=rng.randrange(1,(1<<(k-i))+1);a=u*v
        if a>A:continue
        tau,fs=forms_from_divisors(a,D)
        ticket=rng.randrange(tau)
        if ticket<len(fs):
            f=fs[ticket];break
    draw=field['draw'];assert count==draw['proposals'] and list(f)==draw['form']
    identity=(1,D%2,(D%2-D)//4)
    B=2*abs(D).bit_length()+8
    key=square_times(f,B,D);exp=power(f,E,D,identity)
    test=square_times(exp,B,D);ok=test==identity
    assert list(key)==draw['key'] and list(test)==draw['identity_test'] and bool(draw['relation'])==ok
    height=0;terminal=();gcds=[]
    if ok:
        terminal=exp
        while exp!=identity:
            height+=1;terminal,exp=exp,compose(exp,exp,D)
            assert height<=B
        if terminal!=identity:
            a,b,c=terminal
            if b==0:sides=(a,c)
            elif abs(b)==a:sides=(a,4*c-a)
            else:
                assert a==c;sides=(2*a-b,2*a+b)
            gcds=sorted({math.gcd(N,s) for s in sides}-{1,N})
    assert height==draw['e'] and list(terminal)==draw['terminal'] and gcds==draw['factors']
    return count


def summary(draws):
    return dict(raw=sum(d['proposals'] for d in draws),relations=sum(d['relation'] for d in draws),
                nonidentity=sum(d['e']>0 for d in draws),splits=sum(bool(d['factors']) for d in draws),
                union=sorted(set(g for d in draws for g in d['factors'])))


def check(job):
    i,record,old=job
    N=record['N'];fields=record['fields'];assert len(fields)==12 and old['N']==N
    primes=[l for l in range(5,fields[-1]['ell']+1,2) if isprime(l)]
    hits=[];events=[]
    forbidden={1:1,3:7,5:5,7:7}[N%8]
    for l,row in zip(primes,record['probes'],strict=True):
        g=math.gcd(l,N);symbol=int(jacobi_symbol(l,N));eligible=g==1 and symbol==-1 and l%8!=forbidden
        assert row==dict(prime=l,gcd=g,jacobi=symbol,accepted=eligible)
        if eligible:hits.append(l)
        if 1<g<N:events.append(g)
    assert hits==[f['ell'] for f in fields]
    for j,f in enumerate(fields):
        assert primes[f['probe']-1]==f['ell'];single(N,f['ell'],j,f)
    assert (fields[0]['ell'],fields[0]['draw'])==(old['helper'],old['draws'][0])
    return dict(index=i,N=N,bits=N.bit_length(),first=fields[0]['ell'],last=fields[-1]['ell'],
       fixed_probes=old['helper_probes'],spread_probes=len(primes),spread_preprocessing=events,
       fixed=summary(old['draws']),spread=summary([f['draw'] for f in fields]),
       successes=[f['ell'] for f in fields if f['draw']['relation']],
       splitting_helpers=[f['ell'] for f in fields if f['draw']['factors']])


if __name__=='__main__':
    src=Path(sys.argv[1]);jobs=[]
    old={r['N']:r for r in json.loads((root/'original_data.json').read_bytes()) if r['arm']=='prime'}
    for row in json.loads((src/'lock.json').read_bytes()):
        assert row['status']=='complete';raw=(src/row['name']).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==row['sha256']
        jobs.append((row['index'],json.loads(raw),old[row['N']]))
    with ProcessPoolExecutor(max_workers=4) as pool:
        result=list(pool.map(check,jobs))
    print(json.dumps(result,indent=2))
