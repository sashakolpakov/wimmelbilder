#!/usr/bin/env python3
"""Exact finite law validation; see the preregistered protocol."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from math import gcd, isqrt, lcm
from pathlib import Path
import json

AP_FIXTURES=[(2048,2048,1),(4096,4096,3),(8192,8192,5),
 (16384,16384,7),(10000,1000,1),(65536,8192,3),(262144,16384,3),
 (5,1,7),(17,2,3),(25,3,4),(100,10,7),(120,120,8)]
MAX=max(A+H for A,H,M in AP_FIXTURES)
spf=list(range(MAX+1))
for p in range(2,isqrt(MAX)+1):
    if spf[p]==p:
        for x in range(p*p,MAX+1,p):
            if spf[x]==x: spf[x]=p

def reference_factors(x):
    out=[]
    while x>1:
        p=spf[x];out.append(p);x//=p
    return out

@lru_cache(maxsize=None)
def trial_factors(x):
    out=[];d=2
    while d*d<=x:
        while x%d==0:out.append(d);x//=d
        d=3 if d==2 else d+2
    if x>1:out.append(x)
    return tuple(out)

@lru_cache(maxsize=None)
def primality_trial(x):
    if x<2:return False
    if x%2==0:return x==2
    return all(x%d for d in range(3,isqrt(x)+1,2))

def ceildiv(a,b):return -(-a//b)
def units(M):return [c for c in range(M) if gcd(c,M)==1]

def reference_pair(x,Z):
    fs=reference_factors(x)
    if fs[-1]>Z:return (x//fs[-1],fs[-1])
    r=1
    for p in fs:
        r*=p
        if r>=Z:return (x//r,r)
    raise AssertionError('main-branch x below threshold')

def canonical_accept(m,r,Z,mf):
    # The prime branch does not factor a composite r.
    if r>Z and primality_trial(r):
        return not mf or mf[-1]<=r
    if r>Z*Z or (mf and mf[-1]>Z):return False
    rf=trial_factors(r)
    if rf and rf[-1]>Z:return False
    fs=sorted(mf+rf);prod=1
    for p in fs:
        prod*=p
        if prod>=Z:return prod==r
    return False

ap=Counter();ap_rows=[];ap_hash=sha256();categories=Counter()
for A,H,M in AP_FIXTURES:
    for c in units(M):
        ap['classes']+=1
        Z=ceildiv(4*M*(A+H),H)
        target=[x for x in range(A,A+H+1) if x%M==c]
        if A<=2*Z*Z:
            ap['direct_classes']+=1;ap['direct_outputs']+=len(target)
            ap['empty_direct_classes']+=not target
            mass={x:Fraction(1,len(target)) for x in target}
            assert not target or sum(mass.values())==1
            assert all(__import__('math').prod(reference_factors(x))==x for x in target)
            ap_rows.append({'A':A,'H':H,'M':M,'c':c,'Z':Z,'direct':True,'outputs':len(target)})
            continue
        assert H>=M and target
        Ds=[];D=1
        while D*M<=H:Ds.append(D);D*=2
        L=len(Ds);K0=ceildiv(4*(H+M),M)
        expected={x:reference_pair(x,Z) for x in target}
        got={};masses=Counter();pairs_seen=set()
        for D in Ds:
            CD=ceildiv(H,M*D)+1
            thin=Fraction(D*CD,K0)
            assert 0<thin<=1
            weight=Fraction(1,L*D*CD)*thin
            assert weight==Fraction(1,L*K0)
            for m in range(D,2*D):
                ap['m_proposals']+=1
                if m>H//M or gcd(m,M)!=1:continue
                mf=trial_factors(m)
                residue=(c*pow(m,-1,M))%M if M>1 else 0
                lower=ceildiv(A,m)
                r0=lower+(residue-lower)%M
                for j in range(CD):
                    ap['pair_proposals']+=1
                    r=r0+M*j;x=m*r
                    if not A<=x<=A+H or r<Z:continue
                    assert x%M==c
                    if not canonical_accept(m,r,Z,mf):continue
                    assert (m,r) not in pairs_seen
                    pairs_seen.add((m,r));got[x]=(m,r);masses[x]+=weight
                    assert trial_factors(m)+trial_factors(r) or x==1
                    assert __import__('math').prod(trial_factors(m)+trial_factors(r))==x
        assert got==expected
        assert all(masses[x]==Fraction(1,L*K0) for x in target)
        assert sum(masses.values())==Fraction(len(target),L*K0)
        ap['main_classes']+=1;ap['main_outputs']+=len(target)
        for x in target:
            fs=reference_factors(x)
            categories['prime']+=len(fs)==1
            categories['repeated_factor']+=len(set(fs))<len(fs)
            categories['tied_largest_prime']+=len(fs)>=2 and fs[-1]==fs[-2] and fs[-1]>Z
            categories['Z_smooth']+=fs[-1]<=Z
            categories['composite_prefix_cofactor']+=not primality_trial(expected[x][1])
            ap_hash.update(f'{A},{H},{M},{c},{x},{expected[x][0]},{expected[x][1]}\n'.encode())
        ap_rows.append({'A':A,'H':H,'M':M,'c':c,'Z':Z,'direct':False,
                       'outputs':len(target),'bands':L,'K0':K0,
                       'acceptance':[len(target),L*K0]})

@lru_cache(maxsize=None)
def brute_witnesses(t,w):
    out=[]
    for d in range(1,isqrt(w)+1):
        if w%d==0:
            e=w//d
            if d<e and d+e<=2*t:out.append((d,e))
    return tuple(out)

fixed=Counter();fixed_hash=sha256();multi_examples=[];empty_examples=[];by_t={}
special={321:1296,397:1600,573:2304}
for t in (9,12,17,25,40,64,100,160,256,321,397,573):
    local=Counter()
    hs=([special[t]] if t in special else
        sorted(h for h in {1,2,t*t//130,t*t//65} if 1<=h<=t*t//65))
    for h in hs:
        W=t*t-h
        assert 1<=h and 64*h<=W
        for B in ([1] if t in special else sorted({1,max(1,h//2),h})):
            assert 1<=B<=h
            for M in (1,2,3,4,5,7,9):
                Mp=lcm(2,M)
                for c in units(M):
                    fixed['classes']+=1;local['classes']+=1
                    lifts=[z for z in range(Mp) if z%M==c and z%2==1]
                    assert len(lifts)==1
                    a=lifts[0];assert gcd(a,Mp)==1
                    reference={}
                    for w in range(W,W+B+1):
                        if w%2==0 or w%M!=c or isqrt(w)**2==w:continue
                        ws=brute_witnesses(t,w)
                        if ws:reference[w]=ws
                    d0=t-isqrt(h);ds=list(range(d0,t+1))
                    Le=ceildiv(4*B,Mp*isqrt(W))+2
                    assert d0>=1
                    proposal=Fraction(1,len(ds)*Le)
                    observed={};mass=Counter();joint={}
                    for d in ds:
                        fixed['d_proposals']+=1
                        if gcd(d,Mp)>1:continue
                        e_low=max(d+1,ceildiv(W,d))
                        er=(a*pow(d,-1,Mp))%Mp
                        e0=e_low+(er-e_low)%Mp
                        for i in range(Le):
                            fixed['pair_proposals']+=1
                            e=e0+Mp*i;w=d*e
                            if not W<=w<=W+B or d+e>2*t or isqrt(w)**2==w:continue
                            assert d<e and w%2==1 and w%M==c
                            C=len(brute_witnesses(t,w));assert C>0
                            observed.setdefault(w,[]).append((d,e))
                            assert (w,d,e) not in joint
                            joint[w,d,e]=proposal/C;mass[w]+=proposal/C
                    observed={w:tuple(ws) for w,ws in observed.items()}
                    assert observed==reference
                    assert all(mass[w]==proposal for w in reference)
                    assert sum(mass.values())==len(reference)*proposal<=1
                    for w,ws in reference.items():
                        C=len(ws)
                        assert all(joint[w,d,e]/mass[w]==Fraction(1,C) for d,e in ws)
                        if C>1:
                            fixed['multiwitness_outputs']+=1;local['multiwitness_outputs']+=1
                            if len(multi_examples)<8:
                                multi_examples.append({'t':t,'W':W,'B':B,'M':M,'c':c,'w':w,'witnesses':ws})
                        fixed_hash.update(f'{t},{W},{B},{M},{c},{w},{ws}\n'.encode())
                    fixed['target_outputs']+=len(reference);local['target_outputs']+=len(reference)
                    fixed['witnesses']+=sum(map(len,reference.values()))
                    if reference:
                        fixed['positive_classes']+=1;local['positive_classes']+=1
                    else:
                        fixed['empty_classes']+=1;local['empty_classes']+=1
                        if len(empty_examples)<8:
                            empty_examples.append([t,W,B,M,c])
    by_t[str(t)]=dict(sorted(local.items()))
assert categories['tied_largest_prime']>0 and categories['Z_smooth']>0
assert categories['composite_prefix_cofactor']>0 and categories['prime']>0
assert fixed['multiwitness_outputs']>0 and fixed['empty_classes']>0
out={'scope':'Exact finite proposal masses and debiasing; no sampling simulation or asymptotic cost test.',
     'protocol_sha256':sha256(Path(__file__).with_name('protocol.md').read_bytes()).hexdigest(),
     'coverage_amendment_sha256':sha256(Path(__file__).with_name('coverage-amendment.md').read_bytes()).hexdigest(),
     'AP':{'counts':dict(sorted(ap.items())),'categories':dict(sorted(categories.items())),
           'cases':ap_rows,'accepted_pair_digest':ap_hash.hexdigest()},
     'fixed_t':{'counts':dict(sorted(fixed.items())),'by_t':by_t,
                'multiwitness_examples':multi_examples,'empty_examples':empty_examples,
                'target_digest':fixed_hash.hexdigest()}}
print(json.dumps(out,indent=2,sort_keys=True))
