#!/usr/bin/env python3
"""Self-contained exact replay of six fixed positive-conic height boxes.

Python standard library + PARI/GP executable. No external research source imports.
The input JSON contains only allowed mathematical coefficients, fixed cutoffs,
and expected point-list digests. GP independently regenerates rational seeds,
parametrizations, and the helper factorization. This is a finite exact census,
not a rate claim for random native inputs.
"""
import argparse
import ast
import hashlib
import itertools
import json
import math
import multiprocessing
from pathlib import Path
import shutil
import subprocess
import time
import traceback

STEM='public-six-conic-height-replay'
FIXTURE='public-six-conic-height-replay-fixture-20261212.json'
PROTOCOL='public-six-conic-height-replay-protocol-20261212.json'


def digest(b):
    return hashlib.sha256(b).hexdigest()


def save(path,value):
    path.write_text(json.dumps(value,indent=2)+'\n')


def determinant(M):
    a,b,c=M
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])


def evaluate(f,m,n):
    return f[0]*m*m+f[1]*m*n+f[2]*n*n


def verify_parametrization(M,A,B,e):
    # Compare every coefficient of the homogeneous quartic identity.
    coeff=[0]*5
    for weight,f in zip((A,-B,-e),M):
        for i in range(3):
            for j in range(3):coeff[i+j]+=weight*f[i]*f[j]
    assert coeff==[0]*5
    minors=[]
    for i,j in itertools.combinations(range(3),2):
        for r,s in itertools.combinations(range(3),2):
            minors.append(M[i][r]*M[j][s]-M[i][s]*M[j][r])
    assert math.gcd(*(x for row in M for x in row))==1
    g2=math.gcd(*minors)
    D=abs(determinant(M))//g2
    assert abs(determinant(M))==4*A*B and g2==2 and D==2*A*B
    return D


def common_projective_directions(M,p):
    if p==2:
        return [(u,v) for u,v in ((1,0),(0,1),(1,1))
                if all(evaluate(f,u,v)%p==0 for f in M)]
    # RREF nullspace of M over F_p, then inverse of the Veronese embedding.
    rows=[[x%p for x in row] for row in M]
    pivots=[];rank=0
    for col in range(3):
        pivot=next((r for r in range(rank,3) if rows[r][col]),None)
        if pivot is None:continue
        rows[rank],rows[pivot]=rows[pivot],rows[rank]
        inv=pow(rows[rank][col],-1,p)
        rows[rank]=[(inv*x)%p for x in rows[rank]]
        for r in range(3):
            if r==rank:continue
            k=rows[r][col]
            rows[r]=[(x-k*y)%p for x,y in zip(rows[r],rows[rank])]
        pivots.append(col);rank+=1
    assert rank==2 # odd primes divide the squarefree helper support only once
    free=next(j for j in range(3) if j not in pivots)
    z=[0,0,0];z[free]=1
    for r,col in enumerate(pivots):z[col]=-rows[r][free]%p
    U,V,W=z
    if (U*W-V*V)%p:return []
    direction=(1,V*pow(U,-1,p)%p) if U else (V*pow(W,-1,p)%p,1)
    assert all(evaluate(f,*direction)%p==0 for f in M)
    return [direction]


def change_variables(f,v,w):
    a,b,c=f;x,y=v;s,t=w
    return (a*x*x+b*x*y+c*y*y,
            2*a*x*s+b*(x*t+y*s)+2*c*y*t,
            a*s*s+b*s*t+c*t*t)


def gauss_forms(forms,positive_index):
    # Integral unimodular changes of both variables, applied to every row.
    rows=[tuple(f) for f in forms]
    if rows[positive_index][0]<0:rows[positive_index]=tuple(-x for x in rows[positive_index])
    for _ in range(10000):
        a,b,c=rows[positive_index]
        assert a>0 and 4*a*c-b*b>0
        if c<a:
            rows=[(r[2],r[1],r[0]) for r in rows]
            continue
        nearest=(b+a)//(2*a)
        if nearest==0:
            assert abs(b)<=a
            return rows
        rows=[(x,y-2*nearest*x,z-nearest*y+nearest*nearest*x) for x,y,z in rows]
    raise RuntimeError('unexpected Gauss iteration limit')


def content_frames(M,primes,positive_index):
    options=[[None]+[(p,u,v) for u,v in common_projective_directions(M,p)] for p in primes]
    frames=[]
    for choices in itertools.product(*options):
        selected=[t for t in choices if t is not None]
        d=math.prod(t[0] for t in selected)
        vertical=math.prod(p for p,u,v in selected if u==0)
        residue=0;modulus=1
        for p,u,v in selected:
            if u==0:continue
            slope=v*pow(u,-1,p)%p
            correction=(slope-residue)*pow(modulus,-1,p)%p
            residue+=modulus*correction;modulus*=p
        # Direct CRT lattice: m=vertical*x, n=residue*m+modulus*y.
        v=(vertical,residue*vertical);w=(0,modulus)
        assert vertical*modulus==d
        transformed=[change_variables(f,v,w) for f in M]
        assert all(c%d==0 for f in transformed for c in f)
        transformed=[tuple(c//d for c in f) for f in transformed]
        frames.append({'content_divisor':d,'forms':gauss_forms(transformed,positive_index)})
    return frames


def ceil_ratio(x,y):
    assert y>0
    return -((-x)//y)


def restrict_leq(intervals,a,b,c,limit):
    """Intersect finite integer intervals with a*x*x+b*x+c <= limit exactly."""
    if a==0:
        if b==0:return intervals if c<=limit else []
        if b>0:
            bound=(limit-c)//b
            return [(lo,min(hi,bound)) for lo,hi in intervals if lo<=min(hi,bound)]
        bound=ceil_ratio(c-limit,-b)
        return [(max(lo,bound),hi) for lo,hi in intervals if max(lo,bound)<=hi]
    if a<0:
        # Integer complement of (-a)x^2+(-b)x+(-c) <= -limit-1.
        bad=restrict_leq(intervals,-a,-b,-c,-limit-1)
        pieces=list(intervals)
        for left,right in bad:
            remaining=[]
            for lo,hi in pieces:
                if right<lo or left>hi:remaining.append((lo,hi));continue
                if lo<left:remaining.append((lo,left-1))
                if right<hi:remaining.append((right+1,hi))
            pieces=remaining
        return pieces
    disc=b*b-4*a*(c-limit)
    if disc<0:return []
    radius=math.isqrt(disc)
    lower=ceil_ratio(-b-radius,2*a);upper=(-b+radius)//(2*a)
    return [(max(lo,lower),min(hi,upper)) for lo,hi in intervals
            if max(lo,lower)<=min(hi,upper)]


def enumerate_box(frames,index,H,A,B,e,deadline,caps):
    found=set();slices=candidates=0
    for frame in frames:
        forms=frame['forms'];a,b,c=forms[index]
        discriminant=4*a*c-b*b
        assert a>0 and discriminant>0
        bound=math.isqrt((4*a*H)//discriminant)
        slices+=bound+1
        if slices>caps['max_integer_slices_per_channel']:raise RuntimeError('slice cap')
        for y in range(bound+1):
            if y%128==0 and time.monotonic()>deadline:raise TimeoutError('channel deadline')
            radius=math.isqrt(4*a*H-discriminant*y*y)
            lower=ceil_ratio(-b*y-radius,2*a);upper=(-b*y+radius)//(2*a)
            if y==0:lower=max(lower,1)
            intervals=[(lower,upper)] if lower<=upper else []
            for j,(aa,bb,cc) in enumerate(forms):
                if j==index:continue
                intervals=restrict_leq(intervals,aa,bb*y,cc*y*y,H)
                intervals=restrict_leq(intervals,-aa,-bb*y,-cc*y*y,H)
            for lo,hi in intervals:
                candidates+=hi-lo+1
                if candidates>caps['max_post_intersection_candidates_per_channel']:raise RuntimeError('candidate cap')
                for x in range(lo,hi+1):
                    if (x-lo)%1024==0 and time.monotonic()>deadline:raise TimeoutError('channel deadline')
                    point=tuple(abs(evaluate(f,x,y)) for f in forms)
                    if min(point)==0 or math.gcd(*point)!=1:continue
                    assert max(point)<=H
                    assert A*point[0]**2-B*point[1]**2==e*point[2]**2
                    found.add(point)
                    if len(found)>caps['max_points_per_channel']:raise RuntimeError('point cap')
    return sorted(found,key=lambda p:(max(p),p)),{'integer_slices':slices,'post_intersection_candidates':candidates,'content_frames':len(frames)}


def run_one(channel,preparation,caps,path):
    begin=time.monotonic();answer={'row':channel['row'],'channel':channel['channel'],
      'N':channel['N'],'A':channel['A'],'B':channel['B'],'eps':channel['eps'],
      'height_cutoff':channel['height_cutoff'],'preparation':preparation,'status':'started'}
    try:
        A=channel['A'];B=channel['B'];e=channel['eps'];N=channel['N'];H=channel['height_cutoff']
        seed,M,factors=preparation
        assert len(seed)==3 and A*seed[0]**2-B*seed[1]**2==e*seed[2]**2
        D=verify_parametrization(M,A,B,e)
        assert math.prod(p**a for p,a in factors)==D and all(a==1 for p,a in factors)
        primes=[p for p,a in factors]
        assert all(p>=2 and all(p%d for d in range(2,math.isqrt(p)+1)) for p in primes)
        index=0 if e==1 else 1
        frames=content_frames(M,primes,index)
        points,stats=enumerate_box(frames,index,H,A,B,e,begin+caps['cap_seconds_per_channel']-.25,caps)
        raw=[list(p) for p in points]
        point_hash=digest(json.dumps(raw,separators=(',',':')).encode())
        assert len(points)==channel['expected_positive_primitive_count']
        assert point_hash==channel['expected_points_sha256']
        rows=[]
        for rank,p in enumerate(points,1):
            gs=[math.gcd(x,N) for x in p]
            rows.append({'rank':rank,'point':list(p),'height':max(p),'coordinate_gcds':gs,
                         'hit':any(1<g<N for g in gs)})
        answer.update(status='PASS',points=rows,point_list_sha256=point_hash,point_count=len(rows),
          hit_count=sum(p['hit'] for p in rows),first_hit=next((p for p in rows if p['hit']),None),
          last_height_tie_count=sum(p['height']==H for p in rows),statistics=stats)
    except Exception as exc:
        answer.update(status='ERROR_OR_CAP',error=repr(exc),traceback=traceback.format_exc())
    answer['elapsed_seconds']=time.monotonic()-begin
    save(path,answer)


def main():
    here=Path(__file__).resolve().parent
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixture',type=Path,default=here/FIXTURE)
    parser.add_argument('--protocol',type=Path,default=here/PROTOCOL)
    parser.add_argument('--output',type=Path,default=here/'public-six-conic-height-replay-results-20261212.json')
    args=parser.parse_args()
    fixture_bytes=args.fixture.read_bytes();fixture=json.loads(fixture_bytes)
    caps=json.loads(args.protocol.read_text())
    assert digest(fixture_bytes)==caps['fixture_sha256']
    channels=fixture['channels'];assert len(channels)==6
    gp=shutil.which('gp')
    if gp is None:raise RuntimeError('PARI/GP executable gp is required')
    commands=[]
    for c in channels:
        A=c['A'];B=c['B'];e=c['eps']
        commands.append(f'Q=matdiagonal([{A},-{B},{-e}]);v=qfsolve(Q);M=qfparam(Q,v,3);f=factor(2*{A}*{B});print([Vec(v),vector(3,i,vector(3,j,M[i,j])),vector(matsize(f)[1],i,[f[i,1],f[i,2]])]);')
    begin=time.monotonic()
    prep=subprocess.run([gp,'-q','-f'],input='\n'.join(commands)+'\n',capture_output=True,text=True,timeout=caps['pari_timeout_seconds'],check=True)
    assert not prep.stderr.strip(),prep.stderr
    preparations=[ast.literal_eval(line) for line in prep.stdout.splitlines() if line.strip()]
    assert len(preparations)==6
    context=multiprocessing.get_context('fork' if 'fork' in multiprocessing.get_all_start_methods() else 'spawn')
    outputs=[]
    for i,(channel,prepared) in enumerate(zip(channels,preparations)):
        temp=args.output.with_name(args.output.stem+f'.channel{i}.json')
        process=context.Process(target=run_one,args=(channel,prepared,caps,temp))
        process.start();process.join(caps['cap_seconds_per_channel'])
        if process.is_alive():
            process.terminate();process.join()
            record={'row':channel['row'],'channel':channel['channel'],'status':'HARD_TIMEOUT'}
        else:record=json.loads(temp.read_text())
        outputs.append(record)
        print(json.dumps({key:record.get(key) for key in ('row','channel','status','point_count','hit_count','first_hit','elapsed_seconds')}),flush=True)
    report={'fixture_sha256':digest(fixture_bytes),'protocol_sha256':digest(args.protocol.read_bytes()),
      'script_sha256':digest(Path(__file__).read_bytes()),'method':'Standalone independent exact implementation; regenerated PARI seeds and helper factorizations; no imported research definitions.',
      'scope':fixture['scope'],'elapsed_seconds':time.monotonic()-begin,'channels':outputs,
      'all_six_pass':all(c['status']=='PASS' for c in outputs)}
    if report['all_six_pass']:
        report['summary']={'points':sum(c['point_count'] for c in outputs),'hits':sum(c['hit_count'] for c in outputs),'channels_with_hits':sum(c['hit_count']>0 for c in outputs)}
    save(args.output,report)
    print('FINAL',report.get('summary'),report['all_six_pass'],flush=True)
    print(args.output.name,len(args.output.read_bytes()),digest(args.output.read_bytes()),flush=True)


if __name__=='__main__':main()
