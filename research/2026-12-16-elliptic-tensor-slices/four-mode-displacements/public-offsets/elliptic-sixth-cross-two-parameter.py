"""Native-factor diagnostic for all nondegenerate centers AND scales on the inert axes."""
from hashlib import shake_256
from itertools import combinations
from math import gcd
from pathlib import Path
import json
import time
from flint import fq_default_ctx, fmpz_mod_poly_ctx, fmpz_mat
from sympy import factorint

base=Path(__file__).resolve().parent
source=json.loads((base/'elliptic-sixth-cross-grade.json').read_text())


def grades(row):
    r,q=int(row['r']),None
    # The archival input key is used only by this native grade.
    checks=row['checks']
    context=fq_default_ctx(modulus=fmpz_mod_poly_ctx(r)([1]*7),var='t')
    t=context.gen()
    X=t+t**2+t**4-t**3-t**5-t**6
    y=t+t**6
    y2=t**2+t**5
    basis=[context(1),y+y2,y*y2]
    coeffs=[list(map(int,e.to_list())) for e in basis]
    for inds in combinations(range(6),3):
        M=fmpz_mat([[v[i] for v in coeffs] for i in inds])
        det=int(M.det())
        if det%r:
            break
    else:
        raise ArithmeticError('dependent cubic basis')
    invdet=pow(det,-1,r)
    def solve(v):
        target=list(map(int,v.to_list()))
        abc=[]
        for col in range(3):
            mat=fmpz_mat(M)
            for i,h in enumerate(inds):
                mat[i,col]=target[h]
            abc.append(int(mat.det())*invdet%r)
        assert sum((context(e)*x for e,x in zip(abc,basis)),context(0))==v
        return abc
    seen={}
    candidates=[]
    torus=r*r-r+1
    for g in sorted({int(h['gcd']) for h in checks}):
        if g==1:
            continue
        assert torus%g==0
        for attempt in range(1000):
            seed=shake_256(f'torus-native/{r}/{g}/{attempt}'.encode()).digest(96)
            values=[int.from_bytes(seed[i:i+16],'big')%r for i in range(0,96,16)]
            gen=context(values)**((r**6-1)//g)
            if gen and all(gen**(g//l)!=1 for l in factorint(g)) and gen**g==1:
                break
        else:
            raise ArithmeticError('no order generator')
        for u in range(1,g):
            xi=gen**u
            key=tuple(map(int,xi.to_list()))
            if key in seen:
                continue
            B=X*(y2-y)*(xi+1)/(xi-1)
            a,b,c=solve(B)
            assert (a*c-b*b)%r==7 and c
            h=pow(c,-1,r)
            C=b*h%r
            z=context(C)+context(h)*X+y
            w=z*(context(C)-context(h)*X+y2)/((context(C)-context(h)*X+y)*(context(C)+context(h)*X+y2))
            assert w==xi
            order=g//gcd(u,g)
            accepting=[t['j'] for t in checks if int(t['gcd'])%order==0]
            assert accepting and (C,h) not in seen.values()
            seen[key]=(C,h)
            candidates.append({'c':str(C),'h':str(h),'order':order,'targets':accepting,'written_seventh_root':bool(xi**7==1)})
    return {'r':str(r),'pairs':candidates}


start=time.process_time()
rows=[grades(row) for row in source['native']]
summary={'axes':len(rows),'pairs':sum(len(r['pairs']) for r in rows),
         'axes_with_pair':sum(bool(r['pairs']) for r in rows),
         'off_seventh':sum(not x['written_seventh_root'] for r in rows for x in r['pairs']),
         'axes_with_off_seventh':sum(any(not p['written_seventh_root'] for p in r['pairs']) for r in rows),
         'cpu_s':round(time.process_time()-start,3)}
(base/'elliptic-sixth-cross-two-parameter.json').write_text(json.dumps({'summary':summary,'rows':rows},indent=1)+'\n')
print(summary)
