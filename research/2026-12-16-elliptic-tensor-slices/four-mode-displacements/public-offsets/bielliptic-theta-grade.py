"""Count all native section matches using affine additions after the blind scans."""
from collections import Counter
from math import gcd
from pathlib import Path
from runpy import run_path
import json

from flint import fmpz

here=Path(__file__).resolve().parent
solver=run_path(str(here/'bielliptic-theta.py'))
keys={}
for row in json.loads((here.parent.parent/'cubic-reproducibility-audit/known-rsa/grading-key.json').read_text()):
    p,q=int(row['p']),int(row['q'])
    keys[p*q]=(p,q)
for line in (here/'elliptic-large-balanced-key.tsv').read_text().splitlines():
    _,p,q=line.split()
    keys[int(p)*int(q)]=(int(p),int(q))
for row in json.loads((here/'elliptic-higher-arity-key.json').read_text()).values():
    p,q=row['primes']
    keys[p*q]=(p,q)


def native(model,start,r,depth):
    a,b,_=tuple(fmpz(v)%r for v in model)
    x0,y0=(fmpz(v)%r for v in start)
    x,y=x0,y0
    rows=[]
    for i in range(depth):
        if x==x0:
            assert (y+y0)%r!=0
            slope=(3*x*x+2*a*x+b)*pow(2*y%r,-1,r)%r
        else:
            slope=(y-y0)*pow((x-x0)%r,-1,r)%r
        u=(slope*slope-a-x-x0)%r
        x,y=u,(slope*(x-u)-y)%r
        rows.append((int(x),int(y)))
    return rows


def crosscount(xs,ys):
    count=Counter(xs)
    return sum(count[v] for v in ys)


result={}
for group,shards,size in [('hard',1,28),('known',1,28),('matched',1,28),('holdout',3,160)]:
    rows=[json.loads(line) for sh in range(shards) for line in
          (here/f'bielliptic-theta-{group}-{sh}.jsonl').read_text().splitlines()]
    assert len(rows)==len({r['id'] for r in rows})==size
    counts=Counter()
    times=Counter()
    witnesses=[]
    for row in rows:
        n=int(row['n'])
        if row['setup_guard']:
            g=int(row['setup_guard'][-1])
            if 1<g<n:
                assert n%g==0
                counts['proper_setup']+=1
            continue
        e1,e2,p0,qs=solver['models'](n)
        a,b,c=e1
        first = {r:native(e1,p0,r,row['first_length']) for r in keys.get(n,())}
        for name,second in zip(('coupled','crossed'),qs):
            info=row[name]
            times[name]+=info['cpu_including_shared']
            gs=[gu for gu in (row['first_guard'],info['second_guard']) if gu]
            if any(1<int(gu[2])<n for gu in gs):
                assert all(n%int(gu[2])==0 for gu in gs)
                counts[name+'_proper_guard']+=1
            if row['first_length']==info['second_length']==row['depth']:
                counts[name+'_full_width']+=1
            w=info['witness']
            if w:
                counts[name+'_split']+=1
                g=int(w['divisor'])
                assert 1<g<n and g*int(w['cofactor'])==n and gcd(int(w['values'][0])-int(w['values'][1]),n)==g
            if n not in keys:
                continue
            lvals=[]; rvals=[]; local_hits=[]
            for prime in keys[n]:
                left=first[prime]
                other=native(e2,second,prime,info['second_length'])
                lu=[x for x,y in left]
                ru=[int(c*pow(fmpz(x),-1,prime)%prime) for x,y in other]
                local_hits.append(crosscount(lu,ru));lvals.append(lu);rvals.append(ru)
                if w:
                    i,j=w['multipliers']
                    x,y=left[i-2];t,v=other[j-2]
                    assert (x*t-c)%prime==0 if prime==g else (x*t-c)%prime!=0
                    if prime==g:
                        if y and v:
                            original=(c*y*pow(x*v,-1,prime))%prime
                            assert (original**2-x)%prime==0 and (c*y-v*original**3)%prime==0
                            counts[name+'_lifted_genus_two']+=1
                            known_x=any((x-qx)%prime==0 for qx in (p0[0],c*pow(qs[1][0],-1,prime)))
                            if known_x:
                                counts[name+'_printed_witness_at_origin_fold']+=1
                            witnesses.append(dict(id=row['id'],arm=name,divisor=str(g),
                                multipliers=[i,j],local_x=str(original),local_y=str(y),origin_fold=known_x))
                        else:
                            assert y==v==0
                            counts[name+'_weierstrass_witness']+=1
            paired_l=list(zip(*lvals));paired_r=list(zip(*rvals))
            global_count=crosscount(paired_l,paired_r)
            assert info['global_equal_values']==len(set(paired_l)&set(paired_r))
            exclusive=sum(local_hits)-2*global_count
            assert bool(w)==bool(exclusive)
            counts[name+'_verified_grids']+=1
            counts[name+'_proper_index_pairs']+=exclusive
    result[group]=dict(inputs=size,counts=counts,
                       cpu_including_shared={name:round(t,4) for name,t in times.items()},
                       witnesses=witnesses)
    print(group,counts)
(here/'bielliptic-theta-grade.json').write_text(json.dumps(result,indent=1)+'\n')
