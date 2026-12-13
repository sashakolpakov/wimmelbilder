"""Exact rational regression for monotone row contraction and tensor angles."""
from fractions import Fraction as F
from math import gcd
from random import Random
from collections import Counter
import json

MODULI=(35,45,75,105,143,225,385,1573)


def primes(n):
    result=[];d=2
    while d*d<=n:
        if n%d==0:
            result.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:result.append(n)
    return result


def psd(A):
    A=[list(row) for row in A]
    for k in range(len(A)):
        pivot=A[k][k]
        assert pivot>=0
        if not pivot:
            assert all(A[k][j]==0 for j in range(k+1,len(A)))
            continue
        for i in range(k+1,len(A)):
            for j in range(i,len(A)):
                A[i][j]-=A[i][k]*A[k][j]/pivot
                A[j][i]=A[i][j]
    return True


def gram_data(n,K,d):
    basis=[]
    for piece in range(K):
        lo,hi=piece*n//K,(piece+1)*n//K
        indices=list(range(lo,hi))
        if piece%2:indices.reverse()
        for degree in range(d+1):
            v=[0]*n
            for t,index in enumerate(indices):v[(7+2*index)%n]=t**degree
            basis.append(v)
    totals=list(map(sum,basis));size=len(basis)
    G=[[F(sum(a*b for a,b in zip(basis[i],basis[j])))-F(totals[i]*totals[j],n)
        for j in range(size)] for i in range(size)]
    native=primes(n)
    rows={p:[[sum(v[a] for a in range(r,n,p)) for r in range(p)] for v in basis]
          for p in native}
    L=[[sum((F(p*sum(a*b for a,b in zip(rows[p][i],rows[p][j])),n)
                 -F(totals[i]*totals[j],n) for p in native),F(0))
        for j in range(size)] for i in range(size)]
    M=K*max(1,2*d)
    delta=F(M*sum(native),n)
    assert psd(G) and psd(L)
    assert psd([[G[i][j]-L[i][j] for j in range(size)] for i in range(size)])
    assert psd([[delta*G[i][j]-L[i][j] for j in range(size)] for i in range(size)])
    for p in native:
        for i in range(size):
            projected=[p*rows[p][i][a%p]-totals[i] for a in range(n)]
            assert sum(projected)==0
            for r in range(p):
                assert p*sum(projected[a] for a in range(r,n,p))==n*projected[r]
            for q in native:
                if q!=p:assert all(sum(projected[a] for a in range(r,n,q))==0 for r in range(q))
    assert F(sum(native),n)<=F(2,min(native)-1)
    return G,L,M,delta


def form(G,c):return sum((c[i]*G[i][j]*c[j] for i in range(len(c)) for j in range(len(c))),F(0))
def tensor(A,B):return [[A[i][j]*B[k][l] for j in range(len(A)) for l in range(len(B))]
                       for i in range(len(A)) for k in range(len(B))]
def rat(x):return [x.numerator,x.denominator]


def main():
    counts=Counter();rng=Random(20261213031);spaces=[];saved={}
    for p in (3,5,7,11,13,17):
        for start in (0,1):
            for stride in (1,2):
                table=[]
                for H in range(4*p+4):
                    c=[0]*p
                    for t in range(H):c[(start+stride*t)%p]+=1
                    table.append(c)
                for H,a in enumerate(table):
                    for HH,b in enumerate(table):
                        actual=F(sum(x*y for x,y in zip(a,b)))-F(H*HH,p)
                        r,rr=H%p,HH%p
                        expected=F(min(r,rr))-F(r*rr,p)
                        assert actual==expected and 0<=actual<=min(H,HH)
                        counts["prefix_gram_checks"]+=1
    for n in MODULI:
        native=primes(n)
        for trial in range(16):
            H=rng.randrange(n+1);start=rng.randrange(n)
            values=sorted((rng.randrange(2**(4+trial)) for _ in range(H)),reverse=bool(trial%2))
            f=[0]*n
            for t,a in enumerate(values):f[(start+2*t)%n]=a
            total=sum(f);energy=sum(a*a for a in f)
            for p in native:
                rows=[sum(f[a] for a in range(r,n,p)) for r in range(p)]
                centered=F(sum(a*a for a in rows))-F(total*total,p)
                assert centered<=energy
                counts["monotone_profile_checks"]+=1
        for K in (1,2,3):
            for d in (0,1,2,3):
                G,L,M,delta=gram_data(n,K,d)
                counts["whole_space_gram_inequalities"]+=1
                size=len(G)
                real=[((-1)**i)*(2**80+i+1) for i in range(size)]
                imag=[((-1)**(i//2))*(2**79+3*i+1) for i in range(size)]
                assert form(L,real)+form(L,imag)<=delta*(form(G,real)+form(G,imag))
                counts["large_height_complex_profiles"]+=1
                spaces.append({"n":n,"K":K,"degree":d,"dimension":size,
                               "piece_bound":M,"loss_bound":rat(delta),"nontrivial_bound":delta<1})
                if n in (143,1573) and K==1 and d==2:
                    saved[n]=([[row[j] for j in (1,2)] for row in G[1:]],
                              [[row[j] for j in (1,2)] for row in L[1:]],delta)
    G1,L1,d1=saved[143];G2,L2,d2=saved[1573]
    H1=[[G1[i][j]-L1[i][j] for j in range(2)] for i in range(2)]
    H2=[[G2[i][j]-L2[i][j] for j in range(2)] for i in range(2)]
    G=tensor(G1,G2);H=tensor(H1,H2);retention=(1-d1)*(1-d2)
    assert psd([[H[i][j]-retention*G[i][j] for j in range(4)] for i in range(4)])
    c=[1,2,3,-1]
    assert c[0]*c[3]-c[1]*c[2]!=0
    before,after=form(G,c),form(H,c)
    assert after>=retention*before>0
    sharp=[]
    for p,q in ((5,7),(11,13),(17,19)):
        n=p*q;f=[int(a%p==0) for a in range(n)]
        total=sum(f);energy=sum(a*a for a in f)
        rows=[sum(f[a] for a in range(r,n,p)) for r in range(p)]
        row_energy=F(sum(a*a for a in rows))-F(total*total,p)
        assert row_energy/F(energy)==q*F(p-1,p)
        centered=[F(a)-F(1,p) for a in f]
        norm=sum((a*a for a in centered),F(0))
        projected=[F(p,n)*sum(centered[b] for b in range(a%p,n,p)) for a in range(n)]
        assert projected==centered
        sharp.append({"n":n,"p":p,"q":q,"singleton_pieces":q,
                      "uncentered_row_ratio":rat(row_energy/F(energy)),
                      "centered_sign_pieces":2*q,"centered_loss_fraction":[1,1]})
    print(json.dumps({"scope":"exact known-native-field theorem regression, no projection acquisition",
                      "counts":dict(counts),"spaces":spaces,"sharpness":sharp,
                      "entangled":{"dimensions":[2,2],"coefficient_tensor":c,
                                   "guaranteed_retention":rat(retention),
                                   "actual_retention":rat(after/before)}},indent=2,sort_keys=True))


if __name__=='__main__':main()
