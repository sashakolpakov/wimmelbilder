"""Grade the exact large-index theta hits by independent PARI group multiplication."""
from collections import Counter
import json
from math import gcd,isqrt
from pathlib import Path
import runpy
import subprocess

here=Path(__file__).resolve().parent
small=runpy.run_path(str(here/'bielliptic-theta.py'))
out={}
for group,shards,expected in [('hard',2,28),('known',1,28),('matched',2,28),('holdout',2,160)]:
    rows=[json.loads(line) for j in range(shards) for line in
          (here/f'bielliptic-moving-multipliers-{group}-{j}.jsonl').read_text().splitlines()]
    assert len(rows)==len({r['id'] for r in rows})==expected
    hits=Counter();guards=Counter();units=Counter();witnesses=[]
    for r in rows:
        n=int(r['n'])
        if r['setup_guard']:
            g=int(r['setup_guard'][1]);assert n%g==0
            guards['setup']+=int(1<g<n)
            continue
        e,f,p,qs=small['models'](n)
        plain=small['solve'](r['id'],n,r['depth'])
        for mode in ('coupled','crossed'):
            hits['small-window '+mode]+=int(bool(plain[mode]['witness']))
        for name,ar in r['origins'].items():
            M={'N':n,'N-isqrt':n-isqrt(n),'N2-1':n*n-1}[name]
            for w in ar['walks']:
                if w['guard']:
                    g=int(w['guard'][-1]);assert 1<g<n and n%g==0
                    guards[name]+=1
            units[name]+=int(all(v==r['depth'] for v in ar['lengths']))
            for mode,second in zip(('coupled','crossed'),qs):
                w=ar[mode]['witness']
                if not w:
                    continue
                g=int(w['divisor']);co=int(w['cofactor'])
                assert 1<g<n and g*co==n and gcd(int(w['values'][0])-int(w['values'][1]),n)==g
                offsets=w['offsets']
                vals=[]
                for prime in (g,co):
                    script=[]
                    for model,P,k in ((e,p,M+offsets[0]),(f,second,M+offsets[1])):
                        a,b,c=(u%prime for u in model)
                        script.append(f'E=ellinit([0,{a},0,{b},{c}],{prime});')
                        script.append(f'V=ellmul(E,[{P[0]%prime},{P[1]%prime}],{k});')
                        script.append('print(lift(V[1])," ",lift(V[2]));')
                    proc=subprocess.run(['gp','-fq'],input='\n'.join(script)+'\n',text=True,capture_output=True,check=True)
                    P,Q=[list(map(int,line.split())) for line in proc.stdout.splitlines()]
                    assert (P[0]*Q[0]-e[2])%prime==0 if prime==g else (P[0]*Q[0]-e[2])%prime!=0
                    if prime==g:
                        x=e[2]*P[1]*pow(P[0]*Q[1],-1,prime)%prime
                        assert x*x%prime==P[0] and (Q[1]*x**3-e[2]*P[1])%prime==0
                        vals=[x,P[1]]
                hits[name+' '+mode]+=1
                witnesses.append(dict(id=r['id'],factor=str(g),cofactor=str(co),height=name,
                                      offsets=offsets,arm=mode,genus_two_point=list(map(str,vals))))
    out[group]=dict(inputs=expected,hits=hits,proper_guards=guards,full_completions=units,
                    cpu_s=round(sum(r['cpu_s'] for r in rows),4),witnesses=witnesses)
    print(group,dict(hits),dict(guards),dict(units))
(here/'bielliptic-moving-multipliers-grade.json').write_text(json.dumps(out,indent=1)+'\n')
