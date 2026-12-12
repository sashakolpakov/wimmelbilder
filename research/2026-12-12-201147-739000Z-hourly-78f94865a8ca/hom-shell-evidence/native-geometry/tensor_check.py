#!/usr/bin/env python3
"""Known-field reference control; does not acquire hidden native traces."""
from collections import Counter
from fractions import Fraction
from itertools import product
import json

PRIMES=(5,7,11,13,17,19,23,29,31)

def chi(x,p):
    x%=p
    return 0 if x==0 else (1 if pow(x,(p-1)//2,p)==1 else -1)

def sf(d):
    sign=-1 if d<0 else 1; d=abs(d); out=sign; r=2
    while r*r<=d:
        odd=False
        while d%r==0: d//=r; odd=not odd
        if odd: out*=r
        r+=1
    return out*d

class Field:
    def __init__(self,p):
        self.p=p; self.a=next(a for a in range(2,p) if chi(a,p)==-1)
        self.elements=list(product(range(p),repeat=2))
        self.squares=Counter(self.mul(y,y) for y in self.elements)
    def add(self,x,y): return ((x[0]+y[0])%self.p,(x[1]+y[1])%self.p)
    def neg(self,x): return (-x[0]%self.p,-x[1]%self.p)
    def sub(self,x,y): return self.add(x,self.neg(y))
    def mul(self,x,y):
        return ((x[0]*y[0]+self.a*x[1]*y[1])%self.p,
                (x[0]*y[1]+x[1]*y[0])%self.p)
    def scale(self,c,x): return (c*x[0]%self.p,c*x[1]%self.p)
    def inv(self,x):
        d=pow((x[0]*x[0]-self.a*x[1]*x[1])%self.p,-1,self.p)
        return self.scale(d,(x[0],-x[1]%self.p))
    def model(self,j):
        k=self.mul(j,self.inv(self.sub((1728%self.p,0),j)))
        return self.scale(3,k),self.scale(2,k)
    def trace(self,j):
        A,B=self.model(j)
        count=1
        for x in self.elements:
            rhs=self.add(self.add(self.mul(self.mul(x,x),x),self.mul(A,x)),B)
            count+=self.squares[rhs]
        return self.p*self.p+1-count


def det(matrix):
    a=[[Fraction(x) for x in row] for row in matrix]; d=Fraction(1)
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None: return Fraction(0)
        if j!=i: a[i],a[j]=a[j],a[i]; d=-d
        pivot=a[i][i]; d*=pivot
        for j in range(i+1,len(a)):
            ratio=a[j][i]/pivot
            for k in range(i+1,len(a)): a[j][k]-=ratio*a[i][k]
    return d

def matmul(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]

def identities(Q,T1,T2):
    syl=[[1,-T1,Q,0],[0,1,-T1,Q],[1,-T2,Q,0],[0,1,-T2,Q]]
    resultant=det(syl)
    assert resultant==Q*(T1-T2)**2
    F2=[[0,-Q],[1,T2]]
    F1inv=[[Fraction(T1,Q),1],[Fraction(-1,Q),0]]
    columns=[]
    for i,j in product(range(2),repeat=2):
        A=[[int((a,b)==(i,j)) for b in range(2)] for a in range(2)]
        image=matmul(matmul(F2,A),F1inv)
        columns.append([image[a][b] for a,b in product(range(2),repeat=2)])
    matrix=[[int(i==j)-columns[j][i] for j in range(4)] for i in range(4)]
    assert Q*det(matrix)==(T1-T2)**2

split=[]; small_failures=[]; direct_count=pair_count=nonisogenous_large=0
for p in PRIMES:
    field=Field(p); records=[]
    for j in range(p):
        if j in (0,1728%p): continue
        A,B=field.model((j,0)); assert A[1]==B[1]==0
        t=-sum(chi(x**3+A[0]*x+B[0],p) for x in range(p))
        T=field.trace((j,0)); assert T==t*t-2*p
        records.append((j,t,T,'supersingular' if t==0 else str(sf(t*t-4*p))))
        direct_count+=1
    local_nonisog=0
    for j1,t1,T1,c1 in records:
        for j2,t2,T2,c2 in records:
            identities(p*p,T1,T2); pair_count+=1
            if c1!=c2:
                local_nonisog+=1
                assert T1!=T2
                residue=(T1-T2)**2%p
                if p>16:
                    assert residue!=0; nonisogenous_large+=1
                elif residue==0:
                    small_failures.append({'p':p,'j1':j1,'j2':j2,'t1':t1,'t2':t2})
    split.append({'p':p,'direct_extension_curves':len(records),
                  'ordered_tensor_matrices':len(records)**2,
                  'certified_nonisogenous_pairs':local_nonisog})

inert=[]
for p in (5,7,11):
    field=Field(p)
    traces={j:field.trace(j) for j in field.elements if j not in ((0,0),(1728%p,0))}
    for j,T in traces.items():
        jbar=(j[0],-j[1]%p)
        assert T==traces[jbar]
        identities(p*p,T,traces[jbar])
    inert.append({'p':p,'direct_extension_curves':len(traces),
                  'zero_discriminants':len(traces)})

print(json.dumps({'scope':'Known-field forward grades only; no native trace acquisition.',
 'split':split,'inert':inert,'totals':{'split_direct_extension_curves':direct_count,
 'split_ordered_tensor_matrices':pair_count,'large_prime_nonisogenous_nonzero_residues':nonisogenous_large,
 'inert_zero_discriminants':sum(x['zero_discriminants'] for x in inert)},
 'nonisogenous_modular_zeros_below_sufficient_cutoff':small_failures,'status':'PASS'},sort_keys=True,indent=2))
