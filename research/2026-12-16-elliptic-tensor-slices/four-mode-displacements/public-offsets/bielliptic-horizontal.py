"""Blind horizontal sections, with the diagonal and both-axis quadratic factor separated."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from runpy import run_path
from time import process_time
from flint import fmpz, fmpz_mod_poly_ctx

here = Path(__file__).resolve().parent
src = run_path(str(here/'bielliptic-theta.py'))
registry = run_path(str(here/'elliptic-twenty-normalized.py'))['inputs']
kinds = ('ordinate','diagonal','quadratic')


def F(x, ec, n):
    a,b,c=ec
    return ((x+a)*x*x+b*x+c)%n


def factor_pair(left, right, ec, n):
    a,b,_=ec
    return (left-right)%n, (left*left+left*right+right*right+a*(left+right)+b)%n


def section(n, left, right, ec):
    cpu=process_time()
    A=[F(x,ec,n) for x in left]
    B=[F(x,ec,n) for x in right]
    witnesses={k:None for k in kinds}
    counts={k:[0,0] for k in kinds}
    opened=0
    if A and B:
        poly=src['base']['Side'](n,fmpz_mod_poly_ctx(n),(0,),[A]).polynomial()
        values=poly.multipoint_evaluate(B)
        for i0 in range(0,len(B),128):
            chunk=values[i0:i0+128]
            product=fmpz(1)
            for v in chunk:product=product*int(v)%n
            if math.gcd(product,n)==1:continue
            for offset,v in enumerate(chunk):
                if math.gcd(int(v),n)==1:continue
                j=i0+offset
                opened+=1
                for i,x in enumerate(A):
                    d=math.gcd(x-B[j],n)
                    if d==1:continue
                    lin,quad=factor_pair(left[i],right[j],ec,n)
                    assert lin*quad%n==(x-B[j])%n
                    for k,z,g in [('ordinate',(x-B[j])%n,d),('diagonal',lin,math.gcd(lin,n)),('quadratic',quad,math.gcd(quad,n))]:
                        if g==1:continue
                        counts[k][int(g==n)]+=1
                        if g<n and witnesses[k] is None:
                            assert n%g==0 and g>1
                            witnesses[k]=dict(i=i+2,j=j+2,left=str(left[i]),right=str(right[j]),left_ordinate2=str(x),right_ordinate2=str(B[j]),evaluand=str(z),gcd=str(g),cofactor=str(n//g))
    return dict(witnesses=witnesses,counts=counts,opened=opened,cpu=process_time()-cpu)


def solve(name,n,depth):
    cpu=process_time()
    row=dict(id=name,n=str(n),depth=depth)
    try:
        e1,e2,p0,qs=src['models'](n)
    except src['Guard'] as ex:
        return dict(**row,guard=list(ex.args),cpu=process_time()-cpu)
    before=process_time()
    v,g0=src['abscissas'](n,e1,p0,depth,reciprocal=e1[2])
    first=process_time()-before
    lanes=[];times=[]
    for q in qs:
        before=process_time()
        lanes.append(src['abscissas'](n,e2,q,depth))
        times.append(process_time()-before)
    row.update(guard=None,guards=[g0]+[g for vs,g in lanes],lengths=[len(v)]+[len(vs) for vs,g in lanes],prep_cpu=[first,*times],
               coupled=section(n,v,lanes[0][0],e2),crossed=section(n,v,lanes[1][0],e2),single=section(n,lanes[0][0],lanes[1][0],e2),cpu=process_time()-cpu)
    return row


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('group',choices=['holdout','hard','known','matched'])
    ap.add_argument('--shard',type=int,default=0)
    ap.add_argument('--shards',type=int,default=1)
    args=ap.parse_args()
    data,ih=registry(args.group)
    protocol=hashlib.sha256((here/'bielliptic-horizontal-protocol.md').read_bytes()).hexdigest()
    path=here/f'bielliptic-horizontal-{args.group}-{args.shard}of{args.shards}.jsonl'
    with path.open('x') as dest:
        for i,(name,n) in enumerate(data):
            if i%args.shards!=args.shard:continue
            row=solve(name,n,2048 if args.group=='holdout' else 512)
            row.update(group=args.group,protocol_sha=protocol,input_sha=ih)
            print(json.dumps(row,separators=(',',':')),file=dest,flush=True)
            if args.group!='holdout' and (row.get('guard') or any(any(row[t]['witnesses'].values()) for t in ['coupled','crossed','single'])):
                print('large',name,flush=True)
    print('complete',path.name)
