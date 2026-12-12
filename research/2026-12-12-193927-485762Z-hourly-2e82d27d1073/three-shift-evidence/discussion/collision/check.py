from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd,prod
from random import Random
import json

def chi(x,p):
    x%=p
    return 0 if x==0 else (1 if pow(x,(p-1)//2,p)==1 else -1)

def pattern(x,p):return chi(x,p),chi(x+1,p)

def batch(n,xs,ys):
    # Receiver receives no factors or native character data.
    coeff=[1]
    for y in ys:
        nxt=[0]*(len(coeff)+1)
        for i,c in enumerate(coeff):nxt[i]=(nxt[i]-y*c)%n;nxt[i+1]=(nxt[i+1]+c)%n
        coeff=nxt
    total=1
    for x in xs:
        v=0
        for c in reversed(coeff):v=(v*x+c)%n
        total=total*v%n
    return gcd(total,n)

def collision():
    rng=Random(202612121);rows=[];pairs=experiments=successes=0
    cats=list(product((-1,1),repeat=2))
    for n,p,q in ((143,11,13),(221,13,17)):
        groups=defaultdict(list)
        for x in range(n):
            if gcd(x*(x+1),n)==1:groups[pattern(x,p),pattern(x,q)].append(x)
        for a in cats:
            c=sum(pattern(x,p)==a for x in range(p))
            for b in cats:
                for d in cats:
                    if b==d:continue
                    left=groups[a,b];right=groups[a,d];hits=0
                    for x in left:
                        for y in right:
                            g=gcd(x-y,n);assert g in (1,p);hits+=int(g==p);pairs+=1
                    assert F(hits,len(left)*len(right))==F(1,c)
                    trial=[]
                    for T in (1,2,4,8):
                        xs=[rng.choice(left) for _ in range(T)];ys=[rng.choice(right) for _ in range(T)]
                        g=batch(n,xs,ys);expected=p if any((x-y)%p==0 for x in xs for y in ys) else 1
                        assert g==expected
                        trial.append(dict(T=T,gcd=g));experiments+=1;successes+=int(g==p)
                    rows.append(dict(n=n,p_pattern=a,q_patterns=(b,d),class_size_p=c,
                         cross_pairs=len(left)*len(right),exact_hit_mass=str(F(hits,len(left)*len(right))),
                         batch_trials=trial))
    return dict(class_pairs=len(rows),cross_pairs=pairs,batch_trials=experiments,
                batch_successes=successes,batch_misses=experiments-successes,cases=rows)

def hit(c,T):
    S=[0]*(T+1);S[0]=1
    for _ in range(T):S=[0]+[j*S[j]+S[j-1] for j in range(1,T+1)]
    falling=1;no=0
    for d in range(min(c,T)+1):
        if d:falling*=c-d+1
        no+=falling*S[d]*(c-d)**T
    return 1-F(no,c**(2*T))

def occupancy():
    brute=0;results=[]
    for c in (2,3,4,7,8,25,26,125):
        for T in ((1,2,3) if c<=4 else (1,2,4,8,16)):
            exact=hit(c,T)
            assert F(T*T,T*T+c-1)<=exact<=min(F(1),F(T*T,c))
            if c<=4:
                hits=0
                for word in product(range(c),repeat=2*T):
                    hits+=bool(set(word[:T])&set(word[T:]));brute+=1
                assert exact==F(hits,c**(2*T))
            results.append(dict(c=c,T=T,probability=str(exact)))
    return dict(brute_list_pairs=brute,cases=results)

def crt(a,b,p,q):return (a+p*((b-a)*pow(p,-1,q)%q))%(p*q)

def poles():
    rows=[];directions=0
    for n,p,q in ((143,11,13),(221,13,17)):
        pp=[(1,t) for t in range(p)]+[(0,1)]
        qq=[(1,t) for t in range(q)]+[(0,1)]
        for x0 in range(n):
            if gcd(x0*(x0+1),n)!=1:continue
            if chi(x0*(x0+1),p)!=1 or chi(x0*(x0+1),q)!=-1:continue
            hits=0
            for (up,vp),(uq,vq) in product(pp,qq):
                u=crt(up,uq,p,q);v=crt(vp,vq,p,q)
                D=((x0+1)*u*u-x0*v*v)%n;g=gcd(D,n)
                assert g in (1,p);hits+=int(g==p);directions+=1
            assert F(hits,(p+1)*(q+1))==F(2,p+1)
            rows.append(dict(n=n,seed=x0,hit_probability=str(F(hits,(p+1)*(q+1)))))
    return dict(seeds=len(rows),directions=directions,cases=rows)

if __name__=='__main__':
    print(json.dumps(dict(collision=collision(),occupancy=occupancy(),poles=poles()),indent=2,sort_keys=True))
