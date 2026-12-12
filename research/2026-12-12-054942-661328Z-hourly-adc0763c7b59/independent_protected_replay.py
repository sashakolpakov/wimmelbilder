"""Replay both square-key banks using PARI ideals, integer factorization, and all lift flips.

First argument is the original spread evidence root. With output redirected to a file,
the full independent rows and conditional signed-basis check are retained.
"""
import hashlib
import json
import math
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from sympy import factorint


GP = r'''
default(realprecision,160);
getid(nf,F,d,barflag)={my(w=if(barflag,d-x,x));return(idealhnf(nf,component(F,1),w-(component(F,2)+d)/2));}
native(nf,P,F,H,d,N,D)={my(a=component(H,1),A=component(F,1),b=component(F,2),c=component(F,3));
if(gcd(N,a)>1,return(-1));
if(gcd(A,N)!=1,for(j=1,2,my(Anew=A+b*j+c*j^2);if(gcd(Anew,N)==1,F=Qfb(Anew,b+2*c*j,c);A=Anew;break)));
if(gcd(A,N)>1,error("half native unit guard"));
my(K=getid(nf,F,d,0),Hb=getid(nf,H,d,1),U=idealmul(nf,idealpow(nf,K,2),Hb));
my(z=vector(2,i,lift(nfbasistoalg(nf,U[,i]))),Q=matrix(2,2,i,k,nfelttrace(nf,Mod(z[i]*subst(z[k],x,d-x),P))));
my(v=qfminim(Q,2*A^2*a,3,2)[3][,1],g=z[1]*v[1]+z[2]*v[2]);
if(nfeltnorm(nf,g)!=A^2*a || idealhnf(nf,g)!=U,error("principal ideal certificate"));
my(root=lift(subst(g,x,Mod(d,N)/2)/A));if((root^2-a)%N,error("native root"));
return(root);}
field(N,D,A,B,C)={my(f=Qfb(A,B,C),d=D%2,P=x^2-d*x+(d^2-D)/4,nf=nfinit(P));
for(arm=0,1,for(j=0,63,my(e=if(arm,2*j+1,2^j),k=qfbred(qfbpow(f,e)),h=qfbred(qfbpow(k,2)),r=native(nf,P,k,h,d,N,D));
print([Vec(h),Vec(k),r])));}
'''


def square_relations(rows, n, factors):
    """Lexicographic pivot over actual rational-prime parity, with position provenance."""
    support = {}
    deps = []
    direct = []
    for i, (ell, j, a, z, mask) in enumerate(rows):
        if math.gcd(a,n) != 1:
            if math.gcd(a,n) < n:
                direct.append(i)
            assert z == -1
            continue
        if a not in factors:
            fact = factorint(a)
            assert math.prod(p**v for p,v in fact.items()) == a
            factors[a] = {p for p,v in fact.items() if v%2}
        vec = factors[a].copy()
        provenance = 1 << i
        while vec:
            p = max(vec)
            if p not in support:
                support[p] = (vec,provenance)
                break
            old, bits = support[p]
            vec ^= old
            provenance ^= bits
        else:
            deps.append(provenance)
    data = []
    for dep in deps:
        s,rt, mask = 1,1,0
        x = dep
        while x:
            low = x & -x
            _,_,a,r,bit = rows[low.bit_length()-1]
            s *= a; rt = rt*r % n; mask ^= bit
            x -= low
        root = math.isqrt(s)
        assert root**2 == s
        ratio = rt*pow(root,-1,n)%n
        assert (ratio**2-1)%n == 0
        data.append((mask,ratio not in (1,n-1)))
    basis = {}
    mixed_zero = False
    for x,v in data:
        while x:
            h = x.bit_length()-1
            if h not in basis:
                basis[h] = (x,v)
                break
            p,w = basis[h];x^=p;v^=w
        else:
            mixed_zero |= v
    masks=list(basis.values())
    flips=[bool(direct or mixed_zero or any(v^((m&t).bit_count()%2) for m,v in masks)) for t in range(4096)]
    return dict(dimension=len(deps),mask_rank=len(masks),mixed_zero=mixed_zero,immediate=direct,
                actual=flips[0],flip_hits=sum(flips)),flips


def run(spread):
    fields=[]
    for row in json.loads((spread/'primary/lock.json').read_bytes()):
        b=(spread/'primary'/row['name']).read_bytes()
        assert row['sha256']==hashlib.sha256(b).hexdigest()
        item=json.loads(b)
        for f in item['fields']:
            fields.append((item['N'],f['ell'],f['D'],f['draw']['form']))
    jobs = ['field('+','.join(map(str,[n,D,*f]))+');' for n,l,D,f in fields]
    process=subprocess.run(['gp','-fq'],input=GP+'\n'.join(jobs)+'\n',text=True,capture_output=True,check=True)
    assert not process.stderr,process.stderr
    values=iter(process.stdout.splitlines());grouped={};records=[]
    for n,ell,D,f in fields:
        lin=grouped.setdefault(n,[[],[]])
        k=len(lin[0])//64
        rec={'N':n,'ell':ell,'banks':[]}
        for i in range(2):
            item=[]
            for j in range(64):
                h, half, root=json.loads(next(values))
                term = 0 if i==0 and j!=0 else (1<<k)
                lin[i].append((ell,j,h[0],root,term))
                item.append([h,half,root])
            rec['banks'].append(item)
        records.append(rec)
    assert next(values,None) is None and len(fields)==144
    cache={}; scores={}
    for n,pair in grouped.items():
        (a,flip_a),(b,flip_b)=[square_relations(v,n,cache) for v in pair]
        joint=[0]*4
        for x,y in zip(flip_a,flip_b,strict=True):
            joint[2*int(x)+int(y)]+=1
        scores[str(n)]={'dyadic':a,'odd':b,'joint_00_01_10_11':joint}
    return {'fields':records,'by_input':scores,'distinct_factored_unit_norms':len(cache)}


if __name__=='__main__':
    print(json.dumps(run(Path(sys.argv[1])),separators=(',',':')))
