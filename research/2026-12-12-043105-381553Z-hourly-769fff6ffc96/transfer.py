"""Compare proper reduced class keys and test the first row and column of each match."""
from collections import defaultdict
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import sys


def form_key(a,b,c):
    """Canonical reduced positive primitive form under determinant-one substitutions."""
    disc=b*b-4*a*c
    assert a>0 and disc<0 and math.gcd(a,b,c)==1
    while True:
        # Shift the second basis vector to put the middle coefficient in (-a,a].
        newb=(b+a-1)%(2*a)-a+1
        q=(newb-b)//(2*a)
        c=a*q*q+b*q+c
        b=newb
        if a>c:
            a,b,c=c,-b,a
            continue
        if a==c and b<0:b=-b
        assert abs(b)<=a<=c and b*b-4*a*c==disc
        return a,b,c


def ideal_key(N,m,t,inverse=False):
    # Ideal kernel of omega -> t has the oriented basis (m,omega-t).
    c=(t*t-t+(N+1)//4)//m
    assert c*m==t*t-t+(N+1)//4
    b=1-2*t
    return form_key(m,-b if inverse else b,c)


def generator(N,m,t):
    """Return a generator when the ideal is principal, with proof by its exact norm."""
    def dot(X,Y):
        x,y=X;u,v=Y
        return (2*x+y)*(2*u+v)+N*y*v
    u,w=(m,0),(-t,1)
    while True:
        if dot(u,u)>dot(w,w):u,w=w,u
        k=round(Fraction(dot(u,w),dot(u,u)))
        if not k:break
        w=tuple(z-k*v for v,z in zip(u,w))
    assert abs(u[0]*w[1]-u[1]*w[0])==m
    assert all((z0+t*z1)%m==0 for z0,z1 in (u,w))
    assert 2*abs(dot(u,w))<=dot(u,u)<=dot(w,w) and dot(u,u)%(4*m)==0
    return u if dot(u,u)==4*m else None


def targets(fixture):
    N=fixture['N']
    for rect in fixture['targets']:
        lo,up=rect['lower'],rect['upper']
        chans=[(name,[l,u],l%N) for name,l,u in zip(('left','center','right'),lo,up)]
        chans.append(('crossed',[lo[0],lo[2],up[0],up[2]],lo[0]*up[2]%N))
        for name,ps,h in chans:
            C=math.prod(ps)
            assert len(ps)==len(set(ps)) and h*h%N==C%N
            roots=[pow(-N%p,(p+1)//4,p) for p in ps]
            assert all(p%8==3 and (r*r+N)%p==0 for p,r in zip(ps,roots))
            for signs in itertools.product((1,-1),repeat=len(ps)):
                t=sum(C//p*pow(C//p,-1,p)*(1-s*r)*pow(2,-1,p) for s,r,p in zip(signs,roots,ps))%C
                assert (t*t-t+(N+1)//4)%C==0
                yield {'b':lo[1],'v':rect['v'],'channel':name,'C':C,'h':h,'t':t}


def resolve(N,d,target,tD):
    dsq=d*d; C=target['C']; tC=target['t']
    assert math.gcd(C,dsq)==1
    t=tC+C*((tD-tC)*pow(C,-1,dsq)%dsq)
    g=generator(N,C*dsq,t)
    if g is None:return None
    x,y=g
    r=(2*x+y)*pow(2*d,-1,N)%N
    assert r*r%N==C%N
    cuts=[math.gcd(r-target['h'],N),math.gcd(r+target['h'],N)]
    assert all(N%v==0 for v in cuts)
    return {**target,'donor_t':tD,'generator':[x,y],'root':r,'gcds':cuts,'split':any(1<v<N for v in cuts)}


def run(fixture):
    N=fixture['N'];seed=fixture['seed'];d,a,b=seed['d'],seed['a'],seed['b']
    C=math.prod([seed['lower'][0],seed['lower'][2],seed['upper'][0],seed['upper'][2]])
    h=seed['lower'][0]*seed['upper'][2]%N
    r=a*pow(d,-1,N)%N
    assert N%8==3 and d%2 and math.gcd(N,C*d)==math.gcd(a,b)==1
    assert a*a+N*b*b==C*d*d and r in (h,(-h)%N)
    t0=(b-a)*pow(2*b,-1,d*d)%(d*d)
    donors=sorted({t0,(1-t0)%(d*d)})
    targetlist=list(targets(fixture))
    left=defaultdict(list); right=defaultdict(list)
    for t in targetlist:left[ideal_key(N,t['C'],t['t'])].append(t)
    for tD in donors:right[ideal_key(N,d*d,tD,inverse=True)].append(tD)
    records=[]; read=set(); full_key_matches=0; bucket_sizes=[]
    for key in sorted(left.keys() & right.keys()):
        ts,ds=left[key],right[key]
        bucket_sizes.append([list(key),len(ts),len(ds)])
        full_key_matches+=len(ts)*len(ds)
        arms=[(ts[0],s) for s in ds]+[(t,ds[0]) for t in ts[1:]]
        for t,s in arms:
            out=resolve(N,d,t,s)
            assert out is not None
            records.append(out)
            read.add((t['C'],t['t'],s))
    direct=[]
    for t in targetlist:
        for s in donors:
            out=resolve(N,d,t,s)
            match=ideal_key(N,t['C'],t['t'])==ideal_key(N,d*d,s,inverse=True)
            assert match==(out is not None)
            if out is not None:direct.append(out)
    assert full_key_matches==len(direct)
    assert all(row in direct for row in records)
    assert any(row['split'] for row in direct)==any(row['split'] for row in records)
    return {'N':N,'donor_root':r,'donor_reference':h,'donor_d':d,'donor_omega_roots_mod_d_squared':donors,
            'original_donor_limitation':'this solver consumes one synchronized point and public helper labels only',
            'rectangles':len(fixture['targets']),'target_ideal_keys_computed':len(targetlist),
            'donor_ideal_keys_computed':len(donors),'matching_buckets':bucket_sizes,
            'row_and_column_generators':records,'direct_comparisons':len(targetlist)*len(donors),
            'direct_principal_matches':len(direct),'direct_informative_matches':sum(x['split'] for x in direct),
            'informative_rectangles':sorted({(x['b'],x['v']) for x in records if x['split']})}


if __name__=='__main__':
    print(json.dumps([run(f) for f in json.loads(Path(sys.argv[1]).read_text())],indent=2))
