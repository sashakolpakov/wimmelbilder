"""Grade the frozen three-way section comparisons after the individual runs close."""
import csv,hashlib,json,math
from collections import Counter,defaultdict
from pathlib import Path
from runpy import run_path
from time import process_time,perf_counter
HERE=Path(__file__).resolve().parent
suite=run_path(str(HERE/'elliptic-hessian-selector.py'))
PARTS=suite['PARTITIONS']
PAIR_INDICES=tuple((i,j) for i in range(4) for j in range(i+1,4))

def counts(values,mod):
    pairs={ij:Counter((a*b)%mod for a in values[ij[0]] for b in values[ij[1]]) for ij in PAIR_INDICES}
    return [sum(v*pairs[j].get(k,0) for k,v in pairs[i].items()) for i,j in PARTS]

def local(n,r,lengths):
    sets=[];labels=[]
    for s,w in enumerate(lengths):
        x,y=[suite['FOUR']['TWO']['draw'](n,s,t)%r for t in ('x','y')]
        b=(y*y-x**3)%r
        labels.append(0 if b==0 else (1 if pow(b,(r-1)//2,r)==1 else -1))
        vals=[]
        for k in range(w):
            assert x and b
            vals.append(-1728*x**3*pow(b,-1,r)%r)
            x=-(x**3+4*b)*pow(3*x*x,-1,r)%r
        sets.append(vals)
    return sets,labels

def mcnemar(g,l):
    n=g+l
    return min(1.,2*sum(math.comb(n,j) for j in range(min(g,l)+1))/2**n) if n else 1.

def native(row,primes):
    n=int(row['n']);p,q=primes;assert p*q==n
    vp,sp=local(n,p,row['lengths']);vq,sq=local(n,q,row['lengths'])
    assert [x*y for x,y in zip(sp,sq)]==row['signs']
    inv=pow(p,-1,q)
    v=[[a+p*((b-a)*inv%q) for a,b in zip(x,y)] for x,y in zip(vp,vq)]
    np,nq,nn=counts(vp,p),counts(vq,q),counts(v,n)
    mixed=[a+b-2*c for a,b,c in zip(np,nq,nn)]
    for k,z in enumerate(row['sections']):
        w=z['witness'];assert bool(w)==(mixed[k]>0),(row['id'],k,mixed,w)
        if w:
            for ij,indices,val in zip(w['lanes'],w['indices'],w['values']):
                assert math.prod(v[i][j] for i,j in zip(ij,indices))%n==int(val)
    return np,nq,nn,mixed

def read_sealed(path):return [json.loads(v) for v in path.read_text().splitlines()]

def main():
    start=process_time();wall=perf_counter()
    allrows=[r for path in sorted(HERE.glob('elliptic-hessian-selector-*of*.jsonl')) for r in read_sealed(path)]
    assert len(allrows)==620
    by={g:{(r['id'],int(r['n'])) for r in allrows if r['cohort']==g} for g in ['fresh','prior','hard','known','matched']}
    assert all(by[g]==set(suite['panels'](g)) for g in by)
    h=hashlib.sha256((HERE/'elliptic-hessian-selector-protocol.md').read_bytes()).hexdigest()
    assert all(r['protocol_sha256']==h for r in allrows)
    old={}
    for g,ss in [('hard',['hard']),('known',['known']),('prior',['other']),('matched',['holdout0','holdout1'])]:
        for s in ss:
            for row in read_sealed(HERE/f'elliptic-hessian-four-{s}.jsonl'):
                if g=='prior' and row['cohort']!='fresh balanced':continue
                w=64 if g=='prior' else 32;old[(g,row['id'])]=row['layers'][f'raw/{w}']['masks']['15']
    key=json.loads((HERE/'elliptic-hessian-selector-grading-key.json').read_text())
    tallies=defaultdict(Counter);graded=[];native_atoms=shared=fresh_guards=0
    for row in allrows:
        g=row['cohort'];n=int(row['n']);hash_arm=row['hashed'];arm=row['selected'];v=[int(bool(x['witness'])) for x in row['sections']]
        t={'n':1,'fixed':v[0],'hash':v[hash_arm],'jacobi':v[arm],'union':max(v),'hash_gain':v[arm]>v[hash_arm],
           'hash_loss':v[arm]<v[hash_arm],'fixed_gain':v[arm]>v[0],'fixed_loss':v[arm]<v[0],
           'hash_decision_changed':arm!=hash_arm,'fixed_decision_changed':arm!=0,'symbol_2_plus_2':sum(row['signs'])==0 and 0 not in row['signs'],
           'arm0':v[0],'arm1':v[1],'arm2':v[2],'cpu_all':row['jacobi_cpu']+row['prep_cpu']+sum(s['cpu'] for s in row['sections']),
           'cpu_fixed_preparation_section':row['prep_cpu']+row['sections'][0]['cpu'],'cpu_jacobi_preparation_section':row['prep_cpu']+row['jacobi_cpu']+row['sections'][arm]['cpu'],'wall_all':row['wall']}
        guard=bool(row['guard_from_symbol']) or any(1<int(e[2])<n for lane in row['guards'] for e in lane)
        sizes=[g];fields=dict(cohort=g,id=row['id'],n=row['n'],width=row['width'],symbols=','.join(map(str,row['signs'])),hash_arm=hash_arm,chosen=arm,guard=int(guard))
        for k,s in enumerate(row['sections']):
            z=s['witness'];fields[f'divisor_{k}']=z['divisor'] if z else ''
            if z:
                a,b=map(int,z['values']);d=int(z['divisor']);assert 1<d<n and int(z['cofactor'])*d==n and math.gcd(a-b,n)==d
        for k in ['p_hits','q_hits','whole_hits','mixed_hits']:
            fields[k]=''
        if g=='fresh':
            sizes+=['fresh-'+row['id'].split('-')[1]];p,q=key[row['id']]
            cp,cq,cn,cm=native(row,[p,q]);native_atoms+=len(cm);fresh_guards+=int(guard)
            for col,z in [('p_hits',cp),('q_hits',cq),('whole_hits',cn),('mixed_hits',cm)]:fields[col]=','.join(map(str,z))
            for role,z in [('p',cp),('q',cq)]:
                for name,a in [('fixed',0),('hash',hash_arm),('jacobi',arm)]:
                    t[f'local_{role}_{name}']=bool(z[a])
            t['whole_tuples']=sum(cn)
            if t['symbol_2_plus_2']:
                imbalance=[abs(sum(row['signs'][i] for i in a)-sum(row['signs'][i] for i in b)) for a,b in PARTS]
                bal=[i for i,c in enumerate(imbalance) if c==0];anti=imbalance.index(4)
                t['two_balanced_wins_on_three_tests']=sum(v[i] for i in bal);t['cluster_wins_on_one_test']=v[anti]
                sizes+=['fresh-2plus2']
        else:
            assert row['sections'][0]['witness']==old[(g,row['id'])];shared+=1
        t.update(guard=guard,all_paid_jacobi=guard or v[arm],all_paid_hash=guard or v[hash_arm],all_paid_fixed=guard or v[0])
        for size in sizes:tallies[size].update(t)
        graded.append(fields)
    for v in tallies.values():
        for comp in ['hash','fixed']:
            v[comp+'_mcnemar_two_sided']=mcnemar(v[comp+'_gain'],v[comp+'_loss'])
    with (HERE/'elliptic-hessian-selector-by-input.tsv').open('w') as f:
        writer=csv.DictWriter(f,list(graded[0]),delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(graded)
    data=dict(h=h,native_partition_checks=native_atoms,reproduced_sealed_prior_witnesses=shared,panels=tallies,grade_cpu=process_time()-start,grade_wall=perf_counter()-wall)
    (HERE/'elliptic-hessian-selector-grade.json').write_text(json.dumps(data,indent=2)+'\n')
    print(native_atoms,shared,dict(tallies['fresh']))
if __name__=='__main__':main()
