"""Partition same-start sections by a literal public left-row Jacobi character."""
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time
import argparse,json
from flint import fmpz

here=Path(__file__).resolve().parent
h=run_path(str(here/'bielliptic-horizontal.py'))
core=h['src']


def scan(n,v,t,e2,inds):
    res=h['section'](n,[v[i] for i in inds],t,e2)
    for w in res['witnesses'].values():
        if w:w['i']=inds[w['i']-2]+2
    return res


def price(n,v,e2,axis=False):
    groups={name:[] for name in ('minus','plus','zero')}
    axisminus=[];guards=[]
    mod=fmpz(n);cpu=process_time()
    for i,value in enumerate(v):
        fv=h['F'](value,e2,n)
        chi=int(fmpz(fv).jacobi(mod))
        groups[('zero','plus','minus')[chi]].append(i)
        if not chi:
            g=gcd(fv,n)
            assert g>1
            guards.append([i+2,str(g)])
        if axis and fmpz(value).jacobi(mod)==-1:axisminus.append(i)
    order=sorted(groups['minus']+groups['plus'],key=lambda i:sha256(f'bielliptic horizontal Jacobi selector/v1|{n}|{i+2}'.encode()).digest())
    groups['hash']=sorted(order[:len(groups['minus'])])
    if axis:
        groups['axisminus']=axisminus
        groups['axishash']=sorted(order[:len(axisminus)])
    return groups,guards,process_time()-cpu


def solve(name,n,depth):
    c=process_time();row=dict(id=name,n=str(n),depth=depth)
    try:e1,e2,p0,qs=core['models'](n)
    except core['Guard'] as exc:return dict(**row,guard=list(exc.args),cpu=process_time()-c)
    v,guard=core['abscissas'](n,e1,p0,depth,reciprocal=e1[2])
    q=[core['abscissas'](n,e2,t,depth) for t in qs]
    common=price(n,v,e2);single=price(n,q[0][0],e2,True)
    row.update(guard=None,source_guards=[guard,q[0][1],q[1][1]],left_lengths=[len(v),len(q[0][0])])
    for a,L,R,info in [('coupled',v,q[0][0],common),('crossed',v,q[1][0],common),('single',q[0][0],q[1][0],single)]:
        groups,guards,t=info
        records={}
        for label,ii in groups.items():
            res=scan(n,L,R,e2,ii)
            if label=='minus':assert all(res['counts'][k][1]==0 for k in h['kinds'])
            records[label]=dict(rows=len(ii),**res)
        row[a]=dict(classes=records,zero_gcds=guards,selector_cpu=t)
    return dict(**row,cpu=process_time()-c)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('group');ap.add_argument('--shard',type=int,default=0);ap.add_argument('--shards',type=int,default=1);args=ap.parse_args()
    data,ih=h['registry'](args.group)
    file=here/f'bielliptic-horizontal-selector-{args.group}-{args.shard}of{args.shards}.jsonl'
    key=sha256((here/'bielliptic-horizontal-selector-protocol.md').read_bytes()).hexdigest()
    with file.open('x') as f:
        for i,(name,n) in enumerate(data):
            if i%args.shards!=args.shard:continue
            row=solve(name,n,2048 if args.group=='holdout' else 512)
            row.update(group=args.group,protocol_sha=key,input_sha=ih)
            print(json.dumps(row,separators=(',',':')),file=f,flush=True)
    print('complete',file.name)
