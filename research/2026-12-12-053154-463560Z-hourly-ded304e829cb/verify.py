"""Recheck final field certificates using a different counting formula and GP arithmetic."""
import itertools
import json
import math
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from sympy import factorint,isprime,kronecker_symbol

here=Path(__file__).resolve().parent
prior=Path(sys.argv[1])
base=json.loads((here/'bounds.json').read_bytes())
extras={(r['index'],r['ell']):r['witnesses'] for r in json.loads((here/'extras.json').read_bytes())}
old={r['N']:r['draws'] for r in json.loads((prior/'original_data.json').read_bytes()) if r['arm']=='prime'}
E=math.lcm(*range(1,1001));E//=E&-E
commands=[]
number=0


def tau_sum(n):
    t=math.isqrt(n)
    return 2*sum(n//i for i in range(1,t+1))-t*t


for row in base:
    i,l,N,D=row['index'],row['helper'],row['N'],row['D']
    src=json.loads((prior/'primary'/f'input-{i:02}.json').read_bytes())
    factors={k for f in src['fields'] for k in f['draw']['factors']}
    assert len(factors)==2 and math.prod(factors)==N and all(isprime(p) for p in factors)
    assert l not in factors and isprime(l)
    assert D==(-l*N if -l*N%4==1 else -4*l*N)
    selected=next(f for f in src['fields'] if f['ell']==l)
    draws=old[N] if src['fields'][0]['ell']==l else [selected['draw']]
    witnesses=[(d['form'],d['key'],m,d['e']) for d,m in zip(draws,row['orders'],strict=True)]
    for x in extras.get((i,l),[]):
        assert x['passed']
        witnesses.append((x['form'],x['key'],x['order'],x['height']))
    orders=[];heights=[]
    for form,key,m,e in witnesses:
        assert E%m==0
        a,b,c=form;assert b*b-4*a*c==D and math.gcd(a,b,c)==1
        B=2*abs(D).bit_length()+8
        gpkey='['+','.join(map(str,key))+']'
        cmds=[f'Vec(h)=={gpkey}',f'Vec(qfbred(qfbpow(h,{m})))[1]==1',
              f'Vec(qfbred(qfbpow(u,2^{e})))[1]==1']
        if e:cmds.append(f'Vec(qfbred(qfbpow(u,2^{e-1})))[1]!=1')
        cmds += [f'Vec(qfbred(qfbpow(h,{m//p})))[1]!=1' for p in factorint(m)]
        commands.append(f'f=Qfb({a},{b},{c});h=qfbred(qfbpow(f,2^{B}));u=qfbred(qfbpow(f,{E}));print('+'&&'.join(cmds)+')')
        orders.append(m);heights.append(e)
    m=math.lcm(*orders);rank=2 if D%2 else 3
    two=2**(rank+max(0,max(heights)-1))
    Y=math.isqrt((-D)//3)
    # If (xy,W)=1, apply inclusion-exclusion separately to x and to y.
    terms={1:1}
    for p in row['inert_primes']:
        assert isprime(p) and kronecker_symbol(D,p)==-1
        new=defaultdict(int)
        for d,coef in terms.items():
            for t,v in [(1,1),(p,-2),(p*p,1)]:
                new[d*t]+=coef*v
        terms=new
    upper=sum(coeff*tau_sum(Y//d) for d,coeff in terms.items() if d<=Y)
    assert upper==row['norm_upper']
    maximum=upper//(m*two)
    assert maximum>=1 and all(E%(m*d)==0 for d in range(1,maximum+1,2))
    number+=1

done=subprocess.run(['gp','-fq'],input='\n'.join(commands)+'\n',text=True,capture_output=True,check=True)
assert not done.stderr and done.stdout.splitlines()==['1']*len(commands)
print(f'{number} successful fields, {len(commands)} key orders and terminal heights, all upper image bounds one')
