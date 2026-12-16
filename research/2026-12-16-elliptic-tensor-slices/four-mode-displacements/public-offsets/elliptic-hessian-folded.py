"""One folded ratio endpoint covers two disjoint four-lane pairings."""
import argparse,hashlib,json,math,random
from pathlib import Path
from runpy import run_path
from time import process_time,perf_counter
from flint import fmpz_mod_poly_ctx
HERE=Path(__file__).resolve().parent
SELECT=run_path(str(HERE/'elliptic-hessian-selector.py'))
FOUR=SELECT['FOUR']

def batch_invert(values,n):
    prefix=[1]
    for a in values:prefix.append(prefix[-1]*a%n)
    aux=pow(prefix[-1],-1,n);inverse=[0]*len(values)
    for i in range(len(values)-1,-1,-1):
        inverse[i]=aux*prefix[i]%n;aux=aux*values[i]%n
    return inverse

class FoldSide(FOUR['Side']):
    def __init__(self,n,ring,axes,values):
        self.n,self.ring,self.axes=n,ring,axes
        self.entries={};self.extra={};self.poly=None
        a,b=axes;left,right=values[a],values[b]
        ia,ib=batch_invert(left,n),batch_invert(right,n)
        self.values=values;self.ia=ia;self.ib=ib
        for i,x in enumerate(left):
            inv=ia[i]
            for j,y in enumerate(right):
                u=x*ib[j]%n;v=inv*y%n
                # The two summands are each below n.
                z=u+v
                if z>=n:z-=n
                if z not in self.entries:
                    self.entries[z]=(i,j)
                elif z not in self.extra:
                    a0,b0=self.entries[z]
                    first=left[a0]*ib[b0]%n
                    if u!=first and v!=first:
                        self.extra[z]=(i,j)

    def ratio(self,ij):
        i,j=ij;return self.values[self.axes[0]][i]*self.ib[j]%self.n

    def representatives(self,z):
        if z in self.extra:return [self.entries[z],self.extra[z]]
        return [self.entries[z]]

def orient(n,values,left,right,z,w):
    pairs=SELECT['PARTITIONS']
    for a in left.representatives(z):
        for b in right.representatives(w):
            coords={lane:i for side,ix in [(left,a),(right,b)] for lane,i in zip(side.axes,ix)}
            for index in [1,2]:
                aa,bb=pairs[index]
                p,q=[math.prod(values[c][coords[c]] for c in lanes)%n for lanes in [aa,bb]]
                g=math.gcd(p-q,n)
                if 1<g<n:
                    return dict(partition=index,indices=[coords[c] for c in range(4)],values=[str(p),str(q)],
                                ratios=[str(left.ratio(a)),str(right.ratio(b))],folded=[str(z),str(w)],divisor=str(g),cofactor=str(n//g))
    return None

def fold(n,ring,values):
    left=FoldSide(n,ring,(0,1),values);right=FoldSide(n,ring,(2,3),values)
    common=left.entries.keys()&right.entries.keys();counts=[len(left.entries),len(right.entries)]
    for z in common:
        ans=orient(n,values,left,right,z,z)
        if ans:return dict(witness=ans,distinct_counts=counts,common_fold_values=len(common),exit='common')
    found=FOUR['compare'](left,right)
    if not found:return dict(witness=None,distinct_counts=counts,common_fold_values=len(common),exit='clear')
    a,b=map(int,found['values'])
    if tuple(found['lanes'][0])==(2,3):a,b=b,a
    wit=orient(n,values,left,right,a,b)
    assert wit is not None
    return dict(witness=wit,distinct_counts=counts,common_fold_values=len(common),exit='regular')

def explicit(n,ring,values,k):
    a,b=SELECT['PARTITIONS'][k]
    return FOUR['compare'](FOUR['Side'](n,ring,a,values),FOUR['Side'](n,ring,b,values))

def solve(label,n,w):
    c=process_time();t=perf_counter()
    values,guards=SELECT['origins'](n,w);ring=fmpz_mod_poly_ctx(n)
    prep=process_time()-c
    order=sorted(range(3),key=lambda a:hashlib.sha256(f'Hessian folded timing/v1|{n}|{a}'.encode()).digest())
    results={}
    for k in order:
        c=process_time()
        ans=fold(n,ring,values) if k==0 else dict(witness=explicit(n,ring,values,k))
        ans['cpu']=process_time()-c;results[str(k)]=ans
    assert bool(results['0']['witness'])==bool(results['1']['witness'] or results['2']['witness'])
    return dict(id=label,n=str(n),width=w,order=order,guards=guards,lengths=list(map(len,values)),prep_cpu=prep,results=results,wall=perf_counter()-t)

def finite():
    rng=random.Random(1977);checks=0
    for n in [35,55,77,115,385,175]:
        ring=fmpz_mod_poly_ctx(n);unit=[a for a in range(1,n) if math.gcd(a,n)==1]
        for i in range(100):
            values=[[rng.choice(unit) for _ in range(rng.randrange(0,8))] for _ in range(4)]
            a=fold(n,ring,values)['witness']
            assert bool(a)==any(explicit(n,ring,values,j) for j in (1,2))
            checks+=1
    # Deliberately shared integer F cell, mixed inverse orientations;
    # and identical ratio whose square minus one is a proper nonunit.
    for n,values in [(35,[[2],[1],[32],[1]]),(35,[[11],[1],[11],[1]])]:
        a=fold(n,fmpz_mod_poly_ctx(n),values);assert a['exit']=='common',a
        assert int(a['witness']['divisor']) in [5,7]
        checks+=1
    return checks

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--group',choices=['fresh','prior','known','hard','matched']);ap.add_argument('--shards',type=int,default=1);ap.add_argument('--shard',type=int,default=0);ap.add_argument('--selftest',action='store_true')
    args=ap.parse_args()
    if args.selftest:print('exact small comparisons',finite());return
    if not args.group:ap.error('supply --group')
    h=hashlib.sha256((HERE/'elliptic-hessian-folded-protocol.md').read_bytes()).hexdigest()
    filename=f'elliptic-hessian-folded-{args.group}-{args.shard}of{args.shards}.jsonl'
    with (HERE/filename).open('w') as f:
        for i,(label,n) in enumerate(SELECT['panels'](args.group)):
            if i%args.shards!=args.shard:continue
            r=solve(label,n,64 if args.group in ['fresh','prior'] else 32)
            r.update(cohort=args.group,protocol_sha256=h)
            print(json.dumps(r,separators=(',',':')),file=f,flush=True)
    print('complete',filename,flush=True)
if __name__=='__main__':main()
