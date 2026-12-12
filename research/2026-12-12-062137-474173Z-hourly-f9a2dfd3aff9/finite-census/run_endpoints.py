"""Exhaust the predeclared endpoint and controlled restart tests using integral form arithmetic."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import cache
from itertools import product
import json
import math
from pathlib import Path
import sys

from sympy import factorint, nextprime, primerange, sqrt_mod


def fixtures():
    return [int(nextprime(96*2**j)*nextprime(96*2**j+16)) for j in range(5)]+[17*31*47,17**2*31]


def fstring(x):
    f=Fraction(x)
    return f'{f.numerator}/{f.denominator}'


def setup(n,s):
    from original_verifier import canonical, compose
    d=-4*s*n
    bound=math.isqrt(-d//3)
    forms=[]
    for a in range(1,bound+1):
        bs={a-((a-int(r))%(2*a)) for r in sqrt_mod(d,4*a,all_roots=True)}
        for b in sorted(bs):
            c=(b*b-d)//(4*a)
            if math.gcd(a,b,c)==1 and canonical(a,b,c)==(a,b,c):
                forms.append((a,b,c))
    assert forms==sorted(forms)
    loc={f:i for i,f in enumerate(forms)}
    @cache
    def mult(i,j):
        return loc[compose(forms[i],forms[j],d)]
    def inv(i):
        a,b,c=forms[i]
        return loc[canonical(a,-b,c)]
    sq=defaultdict(list)
    for i in range(len(forms)):
        sq[mult(i,i)].append(i)
    assert forms[0][0]==1
    f=len(sq[0])
    assert all(len(group)==f for group in sq.values())
    h=min((i for i in sq if i),default=0)
    J=math.isqrt(bound).bit_length()
    Z=2*bound*(2*bound-1).bit_length()
    return d,forms,loc,mult,inv,sq,h,8*J*Z


def root_events(n,s,pool):
    from original_verifier import canonical
    from public_zero_masks import root_of_product
    d,forms,loc,mult,inv,sq,h,Braw=setup(n,s)
    f=len(sq[0])
    sign_count=2**(len(factorint(n))-1)
    primes=[p for p in pool if pow(-s*n%p,(p-1)//2,p)==1]
    endpoints={p:[i for i,frm in enumerate(forms) if frm[0]==p] for p in primes}
    assert all(len(o)==2 and inv(o[0])==o[1] for o in endpoints.values())
    cells=defaultdict(list)
    for p,ori in endpoints.items():
        representative=min(mult(ori[0],i) for i in sq)
        assert representative==min(mult(ori[1],i) for i in sq)
        cells[representative].append(p)
    aux=loc[canonical(2,0,s*n//2)]
    assert aux!=0 and mult(aux,aux)==0
    @cache
    def tag(half,a,b):
        K=forms[half]
        if math.gcd(K[0],n)>1:
            A,B,C=K
            j=1
            while math.gcd(A+B*j+C*j*j,n)>1:
                j+=1
            K=(A+B*j+C*j*j,B+2*C*j,C)
        z=root_of_product(K,[forms[a],forms[b]],d,n)
        assert z*z%n==(forms[a][0]*forms[b][0])%n
        return min(z,n-z)

    source=sq[h]
    results=[]
    for genus,labels in cells.items():
        m=len(labels); b=labels[0]; anchor=endpoints[b][0]
        rational_transitions=[]
        for ap in primes:
            if ap not in labels: continue
            for a in endpoints[ap]:
                counts=Counter()
                for tp,os in endpoints.items():
                    for t in os:
                        cl=mult(mult(a,t),inv(h))
                        pre=sq.get(cl,[])
                        assert len(pre)==(f if tp in labels else 0)
                        assert all(mult(mult(h,inv(a)),mult(c,c))==t for c in pre)
                        counts[tp]+=len(pre)
                assert all(counts[t]==(2*f if t in labels else 0) for t in primes)
                rational_transitions.append([a,[counts[t] for t in primes]])
        direct=Counter(mult(mult(h,inv(anchor)),mult(c,c)) for c in range(len(forms)))
        assert all(direct[t]==(f if p in labels else 0) for p,os in endpoints.items() for t in os)
        routes={}
        for steps in (2,3):
            denom=m**steps
            repeats=returns=0
            for route in product(labels,repeat=steps):
                seen=(b,)+route
                repeats+=len(set(seen))<len(seen)
                returns+=route[-1]==b
            assert repeats==denom-math.prod(max(0,m-i) for i in range(1,steps+1))
            assert returns*m==denom
            routes[str(steps)]=dict(paths=denom,vertex_repeat=repeats,return_to_start=returns)

        fibers=[]
        controls=Counter()
        fresh_pairs=fresh_mixed=0
        witness=None
        for tprime in labels:
            for t in endpoints[tprime]:
                cs=sq[mult(mult(anchor,t),inv(h))]
                tags=[]
                for g in source:
                    row=[]
                    for c in cs:
                        half=mult(g,c)
                        z=tag(half,anchor,t)
                        row.append(z)
                        assert mult(mult(h,inv(t)),mult(c,c))==anchor
                        c_conj=mult(inv(h),inv(c))
                        assert mult(mult(h,t),mult(c_conj,c_conj))==inv(anchor)
                        c_aux=mult(c,aux)
                        assert c_aux!=c and mult(c,c)==mult(c_aux,c_aux)
                        compare=dict(
                            reverse=tag(half,t,anchor),
                            conjugate=tag(mult(g,c_conj),inv(t),inv(anchor)),
                            auxiliary=tag(mult(g,c_aux),anchor,t))
                        for label,value in compare.items():
                            controls[label+'_records']+=1
                            controls[label+'_mixed']+=z!=value
                    hist=Counter(row)
                    assert len(hist)==sign_count and set(hist.values())=={f//sign_count}
                    fresh_pairs+=f*f
                    fresh_mixed+=f*f-sum(v*v for v in hist.values())
                    if witness is None and len(hist)>1:
                        j=next(j for j,r in enumerate(row) if r!=row[0])
                        cuts=sorted({math.gcd(row[0]+row[j],n),math.gcd(row[0]-row[j],n)}-{1,n})
                        assert cuts
                        witness=dict(b=b,t=tprime,B=forms[anchor],T=forms[t],g=forms[g],h=forms[h],C1=forms[cs[0]],C2=forms[cs[j]],r1=row[0],r2=row[j],cuts=cuts)
                    tags.append(row)
                for column in zip(*tags):
                    hist=Counter(column)
                    assert len(hist)==sign_count and set(hist.values())=={f//sign_count}
                fibers.append(dict(t=tprime,T=t,translators=cs,tags=tags))
        assert Fraction(fresh_mixed,fresh_pairs)==1-Fraction(1,sign_count)
        results.append(dict(genus=genus,labels=labels,anchor=anchor,raw_oriented=fstring(Fraction(f,Braw)),
             raw_rational=fstring(Fraction(2*f,Braw)),raw_any=fstring(Fraction(2*m*f,Braw)),
             mean_wait=fstring(Fraction(Braw,2*m*f)),rational_transitions=rational_transitions,
             routes=routes,fibers=fibers,controls=controls,fresh_pairs=fresh_pairs,
             fresh_mixed=fresh_mixed,witness=witness))
    return dict(s=s,D=d,h=h,classes=forms,h_fiber=source,two_torsion=f,
                raw_denominator=Braw,prime_order=primes,cells=results)


def work(args):
    ix,n,moddir=args
    sys.path.insert(0,moddir)
    T=math.isqrt(n)//8+1
    assert 64*(T-1)**2<n<=64*T*T
    pool=[p for p in primerange(T,2*T+1) if math.gcd(p,6*n)==1 and pow(3,(p-1)//2,p)==p-1]
    groups=[root_events(n,s,pool) for s in (2,6)]
    assert sorted(p for x in groups for p in x['prime_order'])==pool
    mean=None
    if pool:
        a=sum(Fraction(g['raw_denominator']*len(g['cells']),2*g['two_torsion']*len(pool)) for g in groups)
        b=sum(Fraction(len(cell['labels']),len(pool))*Fraction(cell['mean_wait']) for g in groups for cell in g['cells'])
        assert a==b
        mean=fstring(a)
    return dict(index=ix,N=n,set='development' if ix in (0,1,5) else 'held_out',T=T,pool=pool,groups=groups,mixture_wait=mean)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('modules',type=Path,help='Directory containing original_verifier.py, public_zero_masks.py and replay_parity.py')
    p.add_argument('--set',choices=['development','held_out','all'],default='all')
    p.add_argument('--workers',type=int,default=1)
    a=p.parse_args()
    jobs=[(i,n,str(a.modules.resolve())) for i,n in enumerate(fixtures())
          if a.set=='all' or (a.set=='development')==(i in (0,1,5))]
    with ProcessPoolExecutor(max_workers=a.workers) as procs:
        print(json.dumps(list(procs.map(work,jobs)),separators=(',',':')))
