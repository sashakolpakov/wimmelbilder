"""Use the grading factors only after the solver. Classify every proper pivot by local rank."""
from pathlib import Path
from itertools import product
from math import gcd,prod
import json
import subprocess
from flint import fmpz_mod_poly_ctx,fmpz_poly
import runpy

here=Path(__file__).resolve().parent
setup=runpy.run_path(str(here/'elliptic-thirty-setup.py'))
models=json.loads((here/'elliptic-thirty-models.json').read_text())
raw=json.loads((here.parent.parent/'cubic-reproducibility-audit/known-rsa/grading-key.json').read_text())
keys={int(k['p'])*int(k['q']):(int(k['p']),int(k['q'])) for k in raw}
for panel in ('tensor-power-rank-repeat-grade','elliptic-large-balanced-key','elliptic-thirty-constructed-key'):
    for line in (here/(panel+'.tsv')).read_text().splitlines():
        _,p,q,*extra=line.split()
        p,q=int(p),int(q)
        keys[p*q]=p,q
        if extra:
            assert q==int(extra[0])*int(fmpz_poly.cyclotomic(30)(p))+p
            certified=subprocess.run(['gp','-fq','-s','256M'],input=f'print(isprime({p})," ",isprime({q}))\n',text=True,capture_output=True,check=True)
            assert certified.stdout.strip()=='1 1'


def eval_direct(r,n,subset,center,auto):
    ctx=fmpz_mod_poly_ctx(r)
    ring=ctx([int(x) for x in fmpz_poly.cyclotomic(77).coeffs()])
    t=ctx([0,1])
    powers=[ctx([1])]
    for _ in range(76):
        powers.append(powers[-1]*t%ring)
    axes=setup['axes']
    ids=list(map(int,subset))
    def pair(g):
        a=ctx([1]);b=ctx([1])
        for bits in product((0,1),repeat=len(ids)):
            h=g*prod(setup['tau'][j] for j,select in zip(ids,bits) if select)%77
            z=ctx([center])
            for j in ids:
                for i,coeff in enumerate(axes[j].coeffs()):
                    if coeff:
                        z+=powers[(i*h)%77]*int(coeff)
            if sum(bits)%2:
                b=b*z%ring
            else:
                a=a*z%ring
        return a,b
    a,b=pair(1); ag,bg=pair(auto)
    delta=(a.pow_mod(n,ring)*bg-b.pow_mod(n,ring)*ag)%ring
    return ring.gcd(delta).degree()


def rank_cusp_identity():
    # Integer validation independent of the coefficient-register calculation.
    for s,u,v,w in product(range(-2,3),repeat=4):
        diff=s*(s+u+v)*(s+u+w)*(s+v+w)-(s+u)*(s+v)*(s+w)*(s+u+v+w)
        assert diff == -u*v*w*(2*s+u+v+w)


rank_cusp_identity()
def read(kind):
    return [json.loads(s) for s in (here/f'elliptic-thirty-{kind}.jsonl').read_text().splitlines()]
def run():
    native=[]
    for k in raw:
        p,q=int(k['p']),int(k['q'])
        for r,s in [(p,q),(q,p)]:
            if r%7 not in (3,5) or r%11 in (1,10):
                continue
            M=int(fmpz_poly.cyclotomic(30)(r))
            gs=[gcd(M,s-pow(r,j,M)) for j in range(30)]
            native.append({'id':k['challenge'],'r':str(r),'max_gcd':str(max(gs)),
                           'nontrivial':[(i,str(x)) for i,x in enumerate(gs) if x>1]})
    summaries={}; witnesses=[]
    for cohort,expected in [('hard',28),('known',28),('fresh',96),('balanced',28),('constructed',2)]:
        rows=read(cohort)
        assert len(rows)==expected,(cohort,len(rows),expected)
        found={};guard=set(); validated=set(); only_local=set();trials=0
        for entry in rows:
            name=entry['id'];n=int(entry['n'])
            for row in entry['rows']:
                proper_guard=int(row['guard'])
                if 1<proper_guard<n:
                    assert n%proper_guard==0
                    guard.add(name)
                block=row['subset']
                mat=next(m for m in models if ''.join(map(str,m['ids']))==block)
                for a,(label,g) in zip(mat['automorphisms'],row.get('tests',())):
                    trials+=1
                    if label not in ('pivot','content'):
                        continue
                    fac=int(g);assert 1<fac<n and n%fac==0
                    found.setdefault(block,set()).add(name)
                    local=[]
                    if n in keys:
                        for prime in keys[n]:
                            local.append(eval_direct(prime,n,block,row['center'],a))
                        if label=='content':
                            assert local[keys[n].index(fac)]==60
                        if block=='012':
                            if sum(x>0 for x in local)==1:
                                validated.add(name)
                            if local==[0,0]:
                                only_local.add(name)
                    witnesses.append(dict(cohort=cohort,id=name,subset=block,center=row['center'],action=a,
                                          factor=str(fac),kind=label,degrees_in_conductor77=local))
            if cohort=='constructed':
                target=keys[n][0]
                assert any(x.get('broad')==['content',str(target)] for x in entry['rows'])
        full=found.get('012',set());sub=set().union(*(v for k,v in found.items() if k!='012'))
        summaries[cohort]=dict(inputs=expected,trials=trials,cpu_s=round(sum(e['cpu_s'] for e in rows),3),
            full=sorted(full),lower=sorted(sub),guards=sorted(guard),full_only=sorted(full-sub-guard),
            literal_single_prime_sheet=sorted(validated),incidental_pivot=sorted(only_local))
    out={'summary':summaries,'inert_grade':native,'witnesses':witnesses}
    (here/'elliptic-thirty-grade.json').write_text(json.dumps(out,indent=1)+'\n')
    print({k:(len(v['full']),len(v['lower']),len(v['guards']),len(v['full_only']),len(v['literal_single_prime_sheet'])) for k,v in summaries.items()})
    print(len(native),sum(int(x['max_gcd'])==1 for x in native),'inert axes / impossible')

if __name__=='__main__':
    run()
