"""Recompute lift-invariant roots using only N, D, ell and the public square keys."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import itertools
import json
import math
from pathlib import Path
import sys


def root_of_product(half, targets, disc, n):
    from original_verifier import bezout
    from replay_parity import form_basis, mul, norm

    a,b,c = half
    if math.gcd(a,n)>1:
        for j in (1,2):
            x=a+b*j+c*j*j
            if math.gcd(x,n)==1:
                half=(x,b+2*c*j,c)
                break
    A=half[0]
    assert math.gcd(A,n)==1
    delta=disc%2
    constant=(disc-delta)//4
    factors=[form_basis(half,delta)]*2
    for a,b,c in targets:
        factors.append(form_basis((a,-b,c),delta))
    columns=[(1,0)]
    for frame in factors:
        columns=[mul(x,y,delta,constant) for x,y in itertools.product(columns,frame)]
    content=math.gcd(*(v for xy in columns for v in xy))
    columns=[(x//content,y//content) for x,y in columns]
    determinant=A*A*math.prod(f[0] for f in targets)
    index,remainder=divmod(determinant,content*content)
    assert remainder==0
    ht,x0=0,0
    for x,y in columns:
        ht,left,right=bezout(ht,y)
        x0=left*x0+right*x
    width,remainder=divmod(index,ht)
    assert remainder==0
    u,v=(width,0),(x0%width,ht)
    assert all(y%ht==0 and (x-y//ht*v[0])%width==0 for x,y in columns)
    while True:
        if norm(u,delta,constant)>norm(v,delta,constant):
            u,v=v,u
        nu=norm(u,delta,constant)
        dot=2*u[0]*v[0]+delta*(u[0]*v[1]+u[1]*v[0])-2*constant*u[1]*v[1]
        if abs(dot)<=nu:
            break
        q=(dot+nu)//(2*nu)
        v=v[0]-q*u[0],v[1]-q*u[1]
    assert content*content*norm(u,delta,constant)==determinant
    z=content*(2*u[0]+delta*u[1])*pow(2*A,-1,n)%n
    assert z*z%n==math.prod(f[0] for f in targets)%n
    return z


def positions(bits):
    while bits:
        b=bits & -bits
        yield b.bit_length()-1
        bits^=b


def solve(row, arm):
    from original_verifier import compose
    from replay_parity import dependencies
    n=row['N']
    meta=[]
    for field in row['fields']:
        h=tuple(field['h']);d=field['D']
        hh=compose(h,h,d)
        w=h
        prev=None
        # For odd k, known_half represents h^((k+1)/2).
        known_half=h
        for j in range(64):
            odd=arm=='odd' or j==0
            half=known_half if odd else prev
            meta.append((h,w,half,d,odd))
            if j<63:
                if arm=='powers':
                    prev,w=w,compose(w,w,d)
                else:
                    w=compose(w,hh,d)
                    known_half=compose(known_half,h,d)
    unit=[i for i,item in enumerate(meta) if math.gcd(item[1][0],n)==1]
    assert all(math.gcd(f['h'][0],n)==1 for f in row['fields'])
    pivots={}
    root_cache={}
    certificates=[]
    for mask in dependencies([meta[i][1][0] for i in unit]):
        word=sum(1<<unit[j] for j in positions(mask))
        seed=0
        for i in positions(word):
            if meta[i][4]:
                seed^=1<<(i//64)
        while seed and seed.bit_length() in pivots:
            old,comb=pivots[seed.bit_length()]
            seed^=old
            word^=comb
        if seed:
            pivots[seed.bit_length()]=seed,word
            continue
        labels=list(positions(word))
        s2=math.prod(meta[i][1][0] for i in labels)
        s=math.isqrt(s2)
        assert s*s==s2
        counts=[0]*len(row['fields'])
        z=1
        for i in labels:
            h,w,half,d,odd=meta[i]
            if i not in root_cache:
                root_cache[i]=root_of_product(half,[h,w] if odd else [w],d,n)
            z=z*root_cache[i]%n
            counts[i//64]+=int(odd)
        assert all(c%2==0 for c in counts)
        denom=s*math.prod(f['h'][0]**(c//2) for f,c in zip(row['fields'],counts))
        z=z*pow(denom,-1,n)%n
        assert z*z%n==1
        cuts=sorted({math.gcd(z-1,n),math.gcd(z+1,n)}-{1,n})
        certificates.append(dict(words=labels,z=z,cuts=cuts))
    return dict(cached_root_count=len(root_cache),rank=len(pivots),certificates=certificates)


def work(args):
    row,base,norms=args
    sys.path[:0]=[base,norms]
    assert set(row)=={'N','fields'} and all(set(f)=={'ell','D','h'} for f in row['fields'])
    return dict(N=row['N'],powers=solve(row,'powers'),odd=solve(row,'odd'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('keys',type=Path)
    p.add_argument('spread',type=Path);p.add_argument('norms',type=Path);p.add_argument('--workers',default=1,type=int)
    args=p.parse_args()
    jobs=[(r,str(args.spread.resolve()),str(args.norms.resolve())) for r in json.loads(args.keys.read_bytes())]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        print(json.dumps(list(ex.map(work,jobs)),indent=2))
