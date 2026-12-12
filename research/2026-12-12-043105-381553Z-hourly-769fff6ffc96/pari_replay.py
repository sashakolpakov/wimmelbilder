"""Independent PARI form composition on all products of the fixed redacted banks."""
import itertools
import json
from math import gcd,prod
from pathlib import Path
import shutil
import subprocess
import sys


def run_gp(lines):
    prefix=['default(parisizemax,256000000);','default(realprecision,160);']
    res=subprocess.run([shutil.which('gp'),'-fq'],input='\n'.join(prefix+lines)+'\n',
                       text=True,capture_output=True,check=True)
    errors=[l for l in res.stderr.splitlines() if 'Warning: new maximum stack size' not in l]
    assert not errors,errors[:3]
    return [l for l in res.stdout.splitlines() if l.strip()]


def crt(pair):
    r,m=0,1
    for z,p in pair:
        r=r+m*((z-r)*pow(m,-1,p)%p)
        m*=p
    return r


def verify(f):
    N=f['N']; seed=f['seed']; d=seed['d']; m=d*d
    # The two odd-denominator donors already give integral (a-b)+2b*omega.
    b=seed['b']; t=(b-seed['a'])*pow(2*b,-1,m)%m
    dchoices=sorted({t,(1-t)%m})
    ps=sorted({v for r in f['targets'] for v in (r['lower']+r['upper'])})
    roots=dict(zip(ps,map(int,run_gp([f'print(lift(sqrt(Mod(-{N},{p}))))' for p in ps])),strict=True))
    pairs=[]; code=[]
    for r in f['targets']:
        l,u=r['lower'],r['upper']
        data=[(name,[x,y],x%N) for name,x,y in zip(('left','center','right'),l,u)]
        data.append(('crossed',[l[0],l[2],u[0],u[2]],l[0]*u[2]%N))
        for name,pp,h in data:
            C=prod(pp)
            for sg in itertools.product((-1,1),repeat=len(pp)):
                tC=crt([((1-s*roots[p])*pow(2,-1,p)%p,p) for s,p in zip(sg,pp)])
                for tD in dchoices:
                    idx=len(pairs);H=C*m;t=crt([(tC,C),(tD,m)])
                    pairs.append((l[1],r['v'],name,C,h,tC,tD,t))
                    b1,b2=1-2*tC,1-2*tD
                    fq=lambda a,b:f'Qfb({a},{b},{(b*b+N)//(4*a)})'
                    code.append(f'K=qfbred(qfbcomp({fq(C,b1)},{fq(m,b2)}));')
                    # For a principal match, recover the actual generator independently by qfminim.
                    prog=f'G=[{4*H*H},{2*H*(1-2*t)};{2*H*(1-2*t)},{(1-2*t)**2+N}];T=qflllgram(G);S=qfminim(T~*G*T,{4*H},,2);w=T*S[3][,1];print([{idx},S[1],{H}*w[1]-{t}*w[2],w[2]])'
                    code.append('if(Vec(K)[1]==1,'+prog+f',print([{idx},0,0,0]))')
    import ast
    lines=[ast.literal_eval(l) for l in run_gp(code)]
    assert len(lines)==len(pairs) and [v[0] for v in lines]==list(range(len(pairs)))
    acquired=[]
    for idx,num,x,y in lines:
        if not num:continue
        assert num==2
        center,v,name,C,h,tC,tD,t=pairs[idx]
        assert ((2*x+y)**2+N*y*y)==4*C*d*d and (x+t*y)%(C*m)==0
        root=(2*x+y)*pow(2*d,-1,N)%N
        acquired.append((center,v,name,C,tC,tD,min(root,-root%N),tuple(sorted([gcd(h-root,N),gcd(h+root,N)]))))
    return {'N':N,'direct_pairs':len(pairs),'principal_pairs':sorted(acquired)}


def main(fixtures,primary):
    res=[verify(f) for f in json.loads(Path(fixtures).read_text())]
    old=json.loads(Path(primary).read_text())
    for r,o in zip(res,old,strict=True):
        assert (r['N'],r['direct_pairs'])==(o['N'],o['direct_comparisons'])
        prev=sorted((x['b'],x['v'],x['channel'],x['C'],x['t'],x['donor_t'],
                     min(x['root'],-x['root']%o['N']),tuple(sorted(x['gcds']))) for x in o['row_and_column_generators'])
        assert r['principal_pairs']==prev
    return {'scope':'PARI composition, principality, generators and gcds on the same redacted targets; comparison is up to a global sign.',
            'all_compared':True,'panels':res}
if __name__=='__main__':
    print(json.dumps(main(*sys.argv[1:]),indent=2))
