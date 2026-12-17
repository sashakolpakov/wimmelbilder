"""Transport the divided division-polynomial jet by ordinary point additions."""
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import sys
from time import process_time

from flint import fmpz_mod_ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'cm-control'))
from select_curves import select, translation
from division_derivative import evaluate

REPLAY = HERE.parent.parent / 'four-mode-displacements' / 'public-offsets'
STEPS = 256


class Guard(Exception):
    def __init__(self, g, stage):
        self.g = g
        self.stage = stage


def divide(x,y,n,stage):
    try:
        return x * y.inverse()
    except ZeroDivisionError:
        raise Guard(gcd(int(y),n), stage)


def add(P,Q,a,n,stage,doubling=False):
    x,y=P
    u,v=Q
    if doubling:
        slope=divide(3*x*x+a,2*y,n,stage)
    else:
        if x==u:
            if y==v:
                return add(P,Q,a,n,stage,True)
            g=gcd(int(y-v),n)
            if g==1:
                g=gcd(int(y+v),n)
            raise Guard(g,stage)
        slope=divide(y-v,x-u,n,stage)
    X=slope*slope-x-u
    return (X,slope*(x-X)-y),slope


def site(n,A,B,x,steps,grade=False,cached=None):
    start=process_time()
    ring=fmpz_mod_ctx(n)
    d=ring(x)**3+ring(A)*x+B
    a=ring(A)*d**2
    b=ring(B)*d**3
    P=(d*x,d**2)
    Q=P
    Z=ring(0)
    data=dict(x=str(x),step_count=0,jet_hits=[],guard=None)
    phase='seed'
    try:
        for bit in bin(n)[3:]:
            Q,s=add(Q,Q,a,n,'seed:double',True)
            Z=2*Z+s
            if bit=='1':
                Q,s=add(Q,P,a,n,'seed:add')
                Z+=s
        if cached is not None:
            val,div=cached
            assert Z*int(val)==2*d*int(div)
            data['source_seed_matched']=True
        for j in range(steps+1):
            phase='seed' if j==0 else 'transport'
            if grade:
                val,div=evaluate(n,int(a),int(b),int(P[0]))
                assert gcd(val,n)==1 and Z*val==2*P[1]*div,(n,A,B,x,j)
            g=gcd(int(Z),n)
            if g!=1:
                data['jet_hits'].append([j,g])
            data['step_count']=j
            if j<steps:
                phase='transport'
                P,u=add(P,P,a,n,'transport:P',True)
                Q,s=add(Q,Q,a,n,'transport:Q',True)
                Z=2*Z+s
    except Guard as failure:
        data['guard']=[phase,failure.stage,failure.g]
    data['cpu_seconds']=round(process_time()-start,6)
    return data


def run(cohort):
    sources={'historical':HERE.parent/'known-rsa'/'N.tsv',
             'hard':REPLAY/'user-rsa-28-decimals.tsv',
             'ordinary':HERE.parent/'cm-anti-invariant'/'composed-ordinary.tsv',
             'holdout':REPLAY/'certified-mixed-corner-tensor-fresh-inputs.tsv'}
    rows=sources[cohort].read_text().splitlines()
    prior={}
    previous=HERE/f'division-derivative-{cohort}.jsonl'
    if previous.exists():
        for line in previous.read_text().splitlines():
            row=json.loads(line)
            for v in row['results']:
                prior[int(row['n']),int(v['x'])]=(v['plain'],v['divided'])
    with (HERE/f'zeta-transport-{cohort}.jsonl').open('w') as out:
        for row in rows:
            ident,n=row.split();n=int(n)
            curve=select(n)
            result=dict(id=ident,n=str(n),curve=curve,data=[])
            if 'a' in curve:
                for x in (3,translation(n,0)):
                    result['data'].append(site(n,curve['a'],curve['b'],x,STEPS,
                                               cached=prior.get((n,x))))
            print(json.dumps(result),file=out,flush=True)
    print(cohort,len(rows))


def small():
    from itertools import combinations
    primes=(7,11,13,17,19,23,29,31,37)
    cases=[]
    for p,q in combinations(primes,2):
        for x in (2,3,5,7,11,13,17):
            n=p*q
            d=site(n,-1,0,x,10,grade=True)
            cases.append(dict(n=n,data=d))
    (HERE/'zeta-transport-small.json').write_text(json.dumps(cases)+'\n')
    print('small',len(cases))


if __name__=='__main__':
    for cohort in sys.argv[1:]:
        if cohort=='small':
            small()
        else:
            run(cohort)
