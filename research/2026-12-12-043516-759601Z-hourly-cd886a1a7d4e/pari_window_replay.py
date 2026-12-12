"""Independent SL2 form reduction and PARI qfminim replay of the frozen divisor windows."""
import ast
import hashlib
import itertools
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

PROTOCOL_SHA='cc162bdd364308da0071e7067f35ff8a8a5cb47b671a462c7355811e56c68a8d'
INPUT_SHA='d92c051c132136d4520b9b82a499a1646fac9217956a1b34714b5f8e1619950e'
GP_FORM_SCAN=r'''scan(j,M,r,nn,k)={
  my(c=(r^2+nn)/M,old=[M,r;r,c],z=qfbredsl2(Qfb(M,2*r,c)));
  my(t=z[2],co=Vec(z[1]),g=[co[1],co[2]/2;co[2]/2,co[3]]);
  my(V,u,w,a,b,d,ct=0,ls=List(),keys=List(),bound,rad,num=0);
  if(t~*old*t!=g||matdet(t)!=1||matdet(g)!=nn,error("basis mismatch"));
  V=qfminim(g,k^2,,2)[3];
  bound=sqrtint(g[1,1]*k^2\nn);
  for(yy=-bound,bound,
    rad=sqrtint(g[1,1]*k^2-nn*yy^2);
    num+=floor((rad-g[1,2]*yy)/g[1,1])-ceil((-rad-g[1,2]*yy)/g[1,1])+1);
  if(num!=1+2*matsize(V)[2],error("exact disk cardinality"));
  for(ii=1,matsize(V)[2],
    u=V[,ii];
    if(u==[0,0]~||u~*g*u>k^2,error("outside disk"));
    listput(keys,if(u[1]<0||(u[1]==0&&u[2]<0),-u,u));
    if(gcd(u[1],u[2])==1,
      ct++;w=t*u;a=M*w[1]+r*w[2];b=w[2];
      if(gcd(a,b)==1&&issquare((a^2+nn*b^2)/M,&d),listput(ls,[a,b,d]))));
  if(#Set(Vec(keys))!=matsize(V)[2],error("repeated direction"));
  print([j,ct,Vec(ls)]);
};'''


def gp(lines):
    data='\n'.join(['default(realprecision,128);',*lines])+'\n'
    p=subprocess.run([shutil.which('gp'),'-fq'],input=data,capture_output=True,text=True,check=True)
    if p.stderr:raise RuntimeError(p.stderr[:1200])
    return p.stdout.splitlines()


def prime(n):
    return n>=2 and all(n%k for k in range(2,math.isqrt(n)+1))


def combine(moduli,residues):
    M=math.prod(moduli)
    return sum(a*(M//p)*pow(M//p,-1,p) for a,p in zip(residues,moduli))%M


def local_roots(m,N):
    if m==1:return [0]
    n=m;primepowers=[];sets=[]
    p=3
    while n>1:
        if n%p:
            p+=2
            continue
        e=0
        while n%p==0:
            e+=1;n//=p
        rs=[z for z in range(p) if (z*z+N)%p==0]
        t=p
        for i in range(1,2*e):
            rs=[z+t*(-((z*z+N)//t)*pow(2*z,-1,p)%p) for z in rs]
            t*=p
        assert all((z*z+N)%t==0 for z in rs)
        primepowers.append(t);sets.append(rs)
        p+=2
    return sorted(combine(primepowers,choices) for choices in itertools.product(*sets))


def setup(panel):
    N=panel['N']; k=math.isqrt(math.isqrt(N)); ps=[]
    for p in itertools.count(3,2):
        if prime(p) and N%p and any((a*a+N)%p==0 for a in range(1,p)):
            ps.append(p)
        if len(ps)==2:break
    ms={m for m in range(1,64,2) if math.gcd(m,N)==1}
    for p in ps:
        val=p
        while val<=math.isqrt(N):ms.add(val);val*=p
    small={m:local_roots(m,N) for m in sorted(ms)}
    labels=sorted({p for row in panel['rectangles'] for p in row['lower']+row['upper']})
    roots={}
    aux=gp([f'print([isprime({p}),lift(sqrt(Mod(-{N},{p})))])' for p in labels])
    for p,s in zip(labels,aux,strict=True):
        yes,r=ast.literal_eval(s);assert yes and (r*r+N)%p==0;roots[p]=r
    disks=[]; metas={}
    for row in panel['rectangles']:
        l,u=row['lower'],row['upper']
        ch=[(s,[p,q],p%N) for s,p,q in zip(('left','center','right'),l,u)]
        ch.append(('crossed',[l[0],l[2],u[0],u[2]],l[0]*u[2]%N))
        for s,pp,h in ch:
            ident=(l[1],row['v'],s);C=math.prod(pp);metas[ident]=(C,h)
            leafs=itertools.product(*[(roots[p],(-roots[p])%p) for p in pp])
            rr=[combine(pp,t) for t in leafs]
            for m,ss in small.items():
                for a,b in itertools.product(rr,ss):
                    mod=C*m*m
                    r=combine([C,m*m],[a,b]) if m>1 else a
                    assert (r*r+N)%mod==0
                    disks.append((ident,m,mod,r))
    return N,k,ps,small,disks,metas


def check(panel,expected):
    N,k,ps,small,disks,meta=setup(panel)
    lines=[GP_FORM_SCAN,*[f'scan({j},{M},{r},{N},{2*k})' for j,(id,m,M,r) in enumerate(disks)]]
    answers=gp(lines); assert len(answers)==len(disks)
    full={i:set() for i in meta}
    tested=0
    for j,(job,line) in enumerate(zip(disks,answers)):
        ident,m,M,r=job
        i,c,ans=ast.literal_eval(line);assert i==j
        tested+=c
        for a,b,e in ans:
            assert a*a+N*b*b==M*e*e and e<=2*k and e>0 and (a-r*b)%M==0
            assert math.gcd(a,b)==1 and math.gcd(m*e,N)==1
            for aa,bb in ((a,b),(-a,-b)):
                assert (m,aa,bb,e) not in full[ident]
                full[ident].add((m,aa,bb,e))
    got={};normalized={}
    for ident,xx in full.items():
        C,h=meta[ident]; w={}
        for m,a,b,e in xx:
            orbit={(m,sa*a,sb*b,e) for sa,sb in itertools.product((-1,1),repeat=2)}
            assert orbit<=xx
            a,b=abs(a),abs(b);d=m*e
            r=a*pow(d,-1,N)%N; assert r*r%N==C%N
            cuts=(math.gcd(r-h,N),math.gcd(r+h,N))
            w[m,a,b,e]=(d,r,h,*cuts,any(1<g<N for g in cuts))
        normalized[ident]=w
    sr={}
    for row in expected['rows']:
        ident=(row['center'],row['v'],row['channel'])
        sr[ident]={(z['m'],z['a'],z['b'],z['residual']):(z['d'],z['root'],z['h'],*z['gcds'],z['mixed']) for z in row['records']}
        assert len(sr[ident])==len(row['records'])
    assert normalized==sr
    assert tested==expected['tested_primitive_directions_up_to_sign'] and len(disks)==expected['disks']
    assert {str(m):len(r) for m,r in small.items()}==expected['orientation_counts'] and ps==expected['small_split_primes']
    scores={};signed={}
    for mult in (1,2):
        scores[str(mult)]={};signed[str(mult)]={}
        for mode in ('base','all'):
            positive=set();mixed=set();all_signed=set();mixed_signed=set()
            for ident,rows in normalized.items():
                for (m,a,b,e),(d,r,h,lo,hi,hit) in rows.items():
                    if e>mult*k or (mode=='base' and m!=1):continue
                    point=(*ident,a,b,d)
                    positive.add(point)
                    if hit:mixed.add(point)
                    for aa,bb in itertools.product({a,-a},{b,-b}):
                        point_s=(*ident,aa,bb,d)
                        all_signed.add(point_s)
                        if hit:mixed_signed.add(point_s)
            counts=lambda S:{'rectangles':len({r[:2] for r in S}),'points':len(S)}
            scores[str(mult)][mode]={'nonempty':counts(positive),'mixed':counts(mixed)}
            signed[str(mult)][mode]={'nonempty':len(all_signed),'mixed':len(mixed_signed)}
    assert scores==expected['scores']
    return {'N':N,'rectangles':len(panel['rectangles']),'residual_quartic_bound':k,
            'small_split_primes':ps,'replayed_disks':len(disks),'replayed_primitive_directions_up_to_sign':tested,
            'rooted_record_point_gcd_comparison':True,'all_four_signs_verified_prior_to_absolute_values':True,
            'protocol_involution_counts':scores,'signed_point_counts':signed}


def main(directory):
    contents={name:(directory/name).read_bytes() for name in ('protocol.txt','inputs.json','results.json')}
    hashes={name:hashlib.sha256(v).hexdigest() for name,v in contents.items()}
    assert hashes['inputs.json']==INPUT_SHA and hashes['protocol.txt']==PROTOCOL_SHA
    panels=json.loads(contents['inputs.json']);results=json.loads(contents['results.json'])
    assert [p['N'] for p in panels]==[p['N'] for p in results]
    return {'input_sha256':hashes,'math':'Independent finite-field roots, explicit Hensel lifts, proper form SL2 reductions and PARI qfminim enumeration on the resulting Gram matrices. No primary search code is imported.',
            'panels':[check(p,r) for p,r in zip(panels,results)]}
if __name__=='__main__':
    print(json.dumps(main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent),indent=2))
