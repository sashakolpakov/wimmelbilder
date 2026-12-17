"""Native rank classification and exact upper bounds for uniform centers."""
from collections import Counter,defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from math import gcd,lcm,prod
from pathlib import Path
from runpy import run_path
from flint import fmpz_mod_poly_ctx

ROOT=Path(__file__).resolve().parent
NAME='cubic-rank-cayley'
B=lcm(*range(1,4097))


def keys():
    old=run_path(str(ROOT/'cm-line-affine-grade.py'))['load_keys'](False)
    sm=run_path(str(ROOT/'cm-line-small-generator.py'))['prime']
    fresh=run_path(str(ROOT/'cm-five-million-crossing-panel.py'))['fresh_prime']
    for b in (11,15,19,23):
        for k in range(12):
            p,q=sm(b,k,0),sm(b,k,1)
            old[str(p*q)]=(p,q)
    for k in range(12):
        b=27+k%8
        p=fresh(k,0,b,None);q=fresh(k,1,b,p);old[str(p*q)]=(p,q)
    for l in (ROOT.parent/'square-probes/smooth-successor-high-bit/grading-keys.jsonl').read_text().splitlines():
        a=json.loads(l);old[a['n']]=[int(v['r']) for v in a['slots']]
    old['247']=(13,19)
    return old


def native(row,r,elements,rerun):
    n=int(row['n']);a=row['a']
    c=int(row['center'])%r
    ring=fmpz_mod_poly_ctx(r);x=ring.gen();f=x**3-3*x+a
    ffs=[g for g,m in f.factor()[1] for _ in range(m)]
    kinds=sorted(g.degree() for g in ffs)
    ranges={(1,1,1):[r-1]*3,(1,2):[r+1,r*r-1],(3,):[r*r+r+1]}
    total=Fraction(7,r)
    for order in ranges[tuple(kinds)]:
        d1=gcd(B*(n+1),order);d2=gcd(B*(n-1),order)
        total+=Fraction(2*(d1+d2-gcd(d1,d2)),max(1,r-7))
    details=[]
    if rerun and row['cub']:
        base=(c+x)*((c-x).inverse_mod(f))%f
    for ix,wr in enumerate(row['cub']):
        z=ring(list(map(int,wr['z'])))
        if rerun:
            assert pow(base,B*(1,n-1,n+1)[ix],f)==z
        evals=[z%g for g in ffs]
        scalars={int(v[0])%r for v in evals if v.degree()<=0}
        rank=len(scalars)+sum(g.degree() for g,v in zip(ffs,evals) if v.degree()>0)
        assert (int(wr['rank2'])%r==0)==(rank<=2)
        assert (int(wr['rank1'])%r==0)==(rank<=1)
        for wrg,t in zip(wr['ends'],(-1,1)):
            assert (int(wrg)%r==0)==any(v.degree()<=0 and int(v[0])%r==t%r for v in evals)
        details.append({'rank':rank,'scalar_values':list(sorted(scalars)) if elements else [],
                        'nonconstant_component_degrees':[g.degree() for g,v in zip(ffs,evals) if v.degree()>0]})
    return dict(prime=str(r),degrees=kinds,clocks=details),min(1,total)


def main():
    f=ROOT/(NAME+'-rows.jsonl');rows=list(map(json.loads,f.read_text().splitlines()))
    manifest=json.loads((ROOT/(NAME+'-manifest.json')).read_text())
    assert [[r['family'],r['label'],r['n']] for r in rows]==manifest['rows'][:len(rows)]
    keys_by_n=keys()
    groups=defaultdict(Counter);users=[];witnesses=[];bounds=defaultdict(Fraction)
    for r in rows:
        n=int(r['n']);family=r['family'];result=groups[family];result['inputs']+=1
        a=r['a'];result['selected']+=a is not None
        def proper(v):
            v=int(v)
            assert n%v==0
            return 1<v<n
        rank=any(proper(v['rank1']) or proper(v['rank2']) for v in r['cub'])
        cubic=any(proper(g) for v in r['cub'] for g in v['ends'])
        tor=any(proper(g) for v in r['quadratic'] for g in v['ends'])
        guard=proper(r['setup_gcd']) or any(proper(v) for v in r.get('cubic_guards',[])) or proper(r.get('quadratic_guard','1'))
        for w in r['cub']:
            _,b,c=map(int,w['z'])
            assert (b**3-3*b*c*c+a*c**3)%n==int(w['det'])
            assert gcd(n,int(w['det']))==int(w['rank2'])
            result['index_agreements']+=1
        for key,val in [('rank',rank),('cubic_end',cubic),('torus_end',tor),('guard',guard),('exclusive',rank and not (guard or tor or cubic))]:
            result[key]+=int(val)
        result['cpu_s']+=r['cpu_s']
        result['rank_wall_units']+=all(int(v['rank2'])==1 for v in r['cub']) and bool(r['cub'])
        if rank:
            witnesses.append(dict(label=r['label'],family=family,n=r['n'],a=a,cub=r['cub'],cubic_endpoint=cubic,torus_endpoint=tor,guard=guard))
        if family!='hard' and a is not None:
            ps=list(map(int,keys_by_n[r['n']]));assert prod(ps)==n
            native_axes=[];prob=Fraction(0)
            for p in ps:
                axis,rate=native(r,p,rank,rank and family in ('small','fresh','sanity'))
                native_axes.append(axis);prob+=rate
                result['native_ranks_checked']+=len(axis['clocks'])
            if r['cub']:bounds[family]+=min(1,prob)
            users.append(dict(family=family,label=r['label'],axes=native_axes))
    out=dict(rows_sha256=sha256(f.read_bytes()).hexdigest(),inputs=len(rows),groups=groups,witnesses=witnesses,native=users,
             haar_center_expected_rank_or_setup_upper={k:float(v) for k,v in bounds.items()})
    (ROOT/(NAME+'-grade.json')).write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out['groups']));print(out['haar_center_expected_rank_or_setup_upper'])

if __name__=='__main__':main()
