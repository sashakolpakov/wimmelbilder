"""Normalized product sections on twenty Hessian lanes and matched cube-variable controls."""
import argparse,csv,hashlib,itertools,json,math,random
from pathlib import Path
from runpy import run_path
from time import process_time,perf_counter
from flint import fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
base=run_path(str(HERE/'elliptic-hessian-four.py'))
draw=base['TWO']['draw']

def scalar_roots(n,u,width,orbit):
    acc=1;values=[acc];events=[]
    for j in range(1,width):
        d=math.gcd(u,n)
        if d!=1:
            events.append([j,'step',str(d)]);break
        acc=acc*u%n;values.append(acc)
        if orbit and j<width-1:
            v=pow(u,3,n);u=(1+3*u-v)*pow(3*v,-1,n)%n
    return values,events

def true_roots(n,widths):
    raw=[];all_roots=[];guards=[];cells_checked=0
    for s,w in enumerate(widths):
        values,events=base['curve'](n,s,1,w);raw.append(values);guards.append(events)
        if not values:all_roots.append([]);continue
        x,y=draw(n,s,'x'),draw(n,s,'y')
        x3=pow(x,3,n);u=(3*x3-4*y*y)*pow(3*x3,-1,n)%n
        check,stop=scalar_roots(n,u,w,True)
        assert len(check)==len(values)
        if stop:
            assert any(e[0]==stop[0][0] and e[2]==stop[0][2] for e in events)
        inv0=pow(values[0],-1,n)
        roots=[1]
        for i,z in enumerate(values):
            assert pow(roots[-1],3,n)==z*inv0%n and roots[-1]==check[i]
            if i<len(values)-1:roots.append(roots[-1]*(6912-z)*pow(3*z,-1,n)%n)
        all_roots.append(roots);cells_checked+=len(values)
    return raw,all_roots,guards,cells_checked

def sample_scalar(n,s):
    b=n.bit_length();events=[];attempt=0
    while True:
        inp=f'normalized Hessian scalar controls/v1|{n}|{s}|{attempt}'.encode()
        u=int.from_bytes(hashlib.shake_256(inp).digest((b+7)//8),'big')% (1<<b)
        attempt+=1
        if u>=n:continue
        ok=True
        for name,x in [('u-1',u-1),('3u+1',3*u+1)]:
            d=math.gcd(x,n)
            if d!=1:events.append([attempt,name,str(d)]);ok=False
        if ok:return u,events

class ProductTable(base['Side']):
    def __init__(self,n,ring,axes,values,cubes):
        self.n,self.ring,self.axes,self.poly=n,ring,axes,None
        self.entries={};self.multiplicity={};self.reps={};self.has_empty=False
        # Enumerate in exactly the lexicographic index order of the raw comparator.
        states=[(1,())]
        for axis in axes:
            states=[(a*b%n,idx+(j,)) for a,idx in states for j,b in enumerate(values[axis])]
        for a,idx in states:
            z=pow(a,3,n) if cubes else a
            self.entries.setdefault(z,idx);self.multiplicity[z]=self.multiplicity.get(z,0)+1
            if cubes:self.reps.setdefault(z,{}).setdefault(a,idx)
        self.has_empty=bool(states)

def root_probe(n,a,b):
    first=math.gcd(a-b,n);second=math.gcd(a*a+a*b+b*b,n)
    return [(k,str(g)) for k,g in [('difference',first),('cyclotomic',second)] if 1<g<n]

def search(n,values,normalized):
    ring=fmpz_mod_poly_ctx(n);start=process_time()
    left=ProductTable(n,ring,tuple(range(10)),values,normalized)
    right=ProductTable(n,ring,tuple(range(10,20)),values,normalized)
    common=left.entries.keys() & right.entries.keys()
    whole=sum(left.multiplicity[z]*right.multiplicity[z] for z in common)
    empty=int(normalized and left.has_empty and right.has_empty)
    if empty:assert 1 in common and whole>=1
    w=base['compare'](left,right)
    if w:
        ix=w['indices'];w['nonzero_indices']=sum(j!=0 for side in ix for j in side)
        if normalized:assert w['nonzero_indices']>0
    direct=process_time()-start;opened=None;checked=0;start=process_time()
    if normalized:
        for z in sorted(common):
            for a,ia in left.reps[z].items():
                for b,ib in right.reps[z].items():
                    if not any(ia+ib):continue
                    checked+=1;d=root_probe(n,a,b)
                    if d:
                        opened=dict(cube=str(z),roots=[str(a),str(b)],indices=[ia,ib],gcds=d,
                                    divisors=[str(n//int(g)) for k,g in d]);break
                if opened:break
            if opened:break
    return dict(distinct=[len(left.entries),len(right.entries)],whole_values=len(common),whole_tuples=whole,ignored_empty=empty,
                other_whole_tuples=whole-empty,section=w,extra_root=opened,extra_probes=checked,search_cpu=direct,extra_cpu=process_time()-start)

def solve(label,n,bits):
    t=perf_counter();k=10;a,b=divmod(bits,k);widths=[1<<(a+(i<b)) for i in range(k)]*2
    assert len(widths)==20 and math.prod(widths)==1<<(2*bits)
    c=process_time();raw,true,tguards,checked=true_roots(n,widths);true_prep=process_time()-c
    raw_test=search(n,raw,False);true_test=search(n,true,True)
    c=process_time();samples=[sample_scalar(n,s) for s in range(20)];draw_cpu=process_time()-c
    synthetic={};model_guards={}
    for model in ['recurrence','powers']:
        if model=='powers' and bits==10:continue
        c=process_time();v=[scalar_roots(n,u,w,model=='recurrence') for (u,_),w in zip(samples,widths)]
        setup=process_time()-c;ss=[x for x,e in v];s=search(n,ss,True)
        s.update(prep_cpu=setup+draw_cpu,lengths=[len(x) for x in ss])
        synthetic[model]=s;model_guards[model]=[e for x,e in v]
    return dict(id=label,n=str(n),bits=bits,widths=widths,lengths=list(map(len,true)),true_prep_cpu=true_prep,scalar_identity_positions=checked,
                true_guards=tguards,raw=raw_test,normalized=true_test,synthetic=synthetic,independent_draw_guards=[e for u,e in samples],model_guards=model_guards,
                powers_alias_recurrence=bits==10,wall=perf_counter()-t)

def inputs(group):
    if group in ('holdout','matched'):
        path=HERE/('elliptic-higher-arity-holdout.tsv' if group=='holdout' else 'elliptic-large-balanced.tsv')
        return [(name,int(s)) for name,s in (l.split() for l in path.read_text().splitlines())],hashlib.sha256(path.read_bytes()).hexdigest()
    path=HERE/'elliptic-hessian-four-inputs.tsv'
    with path.open() as f:rows=[(r['id'],int(r['n'])) for r in csv.DictReader(f,delimiter='\t') if r['cohort']=={'known':'historical RSA','hard':'hard'}[group]]
    return rows,hashlib.sha256(path.read_bytes()).hexdigest()

def selftest():
    # A true cube-level global equality with a nontrivial native cube-root orientation.
    n=91;vals=[[1,29]]+[[1] for j in range(19)]
    x=search(n,vals,True);assert x['section'] is None and x['ignored_empty']==1 and x['other_whole_tuples']==1
    assert {int(g) for _,g in x['extra_root']['gcds']}=={7,13}
    y=search(n,[[1] for _ in range(20)],True);assert y['extra_root'] is None and y['other_whole_tuples']==0
    rng=random.Random(581);count=0
    for n in (35,77,91,143):
        units=[i for i in range(1,n) if math.gcd(i,n)==1]
        for _ in range(24):
            vals=[[1,rng.choice(units)] if i in [0,1,10,11] else [1] for i in range(20)]
            s=search(n,vals,True);a=[math.prod(x)%n for x in itertools.product(*vals[:10])];b=[math.prod(x)%n for x in itertools.product(*vals[10:])]
            assert bool(s['section'])==any(1<math.gcd(x**3-y**3,n)<n for x in a for y in b)
            assert bool(s['extra_root'])==any((x**3-y**3)%n==0 and root_probe(n,x,y) for x in a for y in b)
            count+=1
    print('exact small layer checks',count+2)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--selftest',action='store_true');ap.add_argument('--group',choices=['holdout','known','hard','matched'])
    ap.add_argument('--shard',type=int,default=0);ap.add_argument('--shards',type=int,default=1);args=ap.parse_args()
    if args.selftest:selftest();return
    if not args.group:ap.error('specify --group')
    data,ih=inputs(args.group);h=hashlib.sha256((HERE/'elliptic-twenty-normalized-protocol.md').read_bytes()).hexdigest()
    out=HERE/f'elliptic-twenty-normalized-{args.group}-{args.shard}of{args.shards}.jsonl'
    with out.open('w') as f:
        for i,(label,n) in enumerate(data):
            if i%args.shards!=args.shard:continue
            r=solve(label,n,12 if args.group=='holdout' else 10);r.update(cohort=args.group,protocol_sha256=h,input_sha256=ih)
            print(json.dumps(r,separators=(',',':')),file=f,flush=True)
            if args.group!='holdout' and any(v['section'] or v['extra_root'] for v in [r['normalized'],*r['synthetic'].values()]):
                print('large split',args.group,label,flush=True)
    print('complete',out.name)
if __name__=='__main__':main()
