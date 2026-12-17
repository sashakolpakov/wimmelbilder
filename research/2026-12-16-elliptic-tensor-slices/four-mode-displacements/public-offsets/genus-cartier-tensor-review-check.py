"""Finite-field checks on direct square-root, Cartier-block, and elliptic-column formulas."""
from itertools import permutations,product
from math import comb
import json
from pathlib import Path
here=Path(__file__).resolve().parent

def mul(a,b,p):
    z=[0]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b):
            z[i+j]=(z[i+j]+v*w)%p
    return z

def powp(a,m,p):
    r=[1]
    while m:
        if m%2:r=mul(r,a,p)
        m//=2
        if m:a=mul(a,a,p)
    return r

def chart(old,c,g,p):
    Q=[0]*(2*g+3)
    for j,a in enumerate(old):
        for h in range(2*g+3-j): Q[h+j]=(Q[h+j]+a*comb(2*g+2-j,h)*pow(-c,h,p))%p
    return Q

def direct(Q,prec,p):
    assert Q[0]%p==1
    inv=[1];out=[1];half=pow(2,-1,p)
    for m in range(1,prec+1):
        inv.append(-sum(Q[j]*inv[m-j] for j in range(1,min(m+1,len(Q))))%p)
        out.append(half*(inv[m]-sum(out[i]*out[m-i] for i in range(1,m)))%p)
    return out

def Hmat(Q,p,g):
    H=powp(Q,(p-1)//2,p)
    return [[H[p*i-j] if 0<=p*i-j<len(H) else 0 for j in range(1,g+1)] for i in range(1,g+1)]

def det(mat):
    def sign(a):return (-1)**sum(a[i]>v for j,v in enumerate(a) for i in range(j))
    def prod(v):
        t=1
        for w in v:t*=w
        return t
    return sum(sign(a)*prod(row[j] for row,j in zip(mat,a)) for a in permutations(range(len(mat))))

def C(n,k):return comb(n,k) if n>=k>=0 else 0

def main():
    blocks=leading=columns=transforms=weighted=rational=0
    for g in range(1,7):
        for r in [2,3,5,8,11,17,23]:
            z=[[C(g+r*i-j,g) for j in range(1,g+1)] for i in range(1,g+1)]
            assert det(z)==r**(g*(g+1)//2);leading+=1
    for g in [1,2,3]:
        for q0 in ([[1,2,-3,1],[1,0,0,0,4]] if g==1 else [[1,0,0,0,0,0,-1],[1,1,2,-3,0,1,2]]):
            for l in [5,7,11]:
                old=Hmat(q0,l,g)
                for c in range(l):
                    Q=chart(q0,c,g,l);H=Hmat(Q,l,g);assert det(old)%l==det(H)%l;transforms+=1
                    t=13;G=direct(Q,l*t*g,l)
                    for i in range(1,g+1):
                        for j in range(1,g+1):
                            assert G[l*t*i-j]==sum(G[t*i-a]*H[a-1][j-1] for a in range(1,g+1))%l;blocks+=1
                    if g==2 and q0[-1]==-1:
                        assert H[0][1]==0 and H[1][1]==old[1][1];columns+=1
                        def val(j):return (G[j]-c*G[j-1])%l
                        assert val(l*t-1)==old[0][0]*val(t-1)%l;weighted+=1
    # y²=f(A-x²)/f(A) with a genuinely different simple polynomial f.
    for p in [5,7,11,13,17,19]:
        f=[1,-1,0,1];A=2
        fA=sum(v*A**i for i,v in enumerate(f))%p
        if fA==0:continue
        base=[0]*7
        for i,v in enumerate(f):
            for j in range(i+1):base[2*j]=(base[2*j]+v*comb(i,j)*A**(i-j)*(-1)**j*pow(fA,-1,p))%p
        H0=Hmat(base,p,2)
        for c in range(p):
            Q=chart(base,c,2,p);H=Hmat(Q,p,2)
            assert H[0][1]==0 and H[1][1]==H0[1][1];columns+=1
    # Rational common-block null with d=2, p=7, q=5. Two distinct simple poles.
    p,q=7,5
    for c1,c2 in product(range(p), repeat=2):
        def B(n):return (c1*pow(2,n,p)+c2*pow(3,n,p))%p
        vals=[sum(B(k*p-1)*comb(q,k)*pow(c,p*(q-k),p) for k in range(1,q+1))%p for c in range(p)]
        assert (not any(vals))==(c1==c2==0);rational+=1
    result=dict(leading_determinants=leading,direct_cartier_entries=blocks,chart_determinants=transforms,fixed_differential_columns=columns,weighted_singleton=weighted,rational_residue_examples=rational)
    (here/'genus-cartier-tensor-review-check.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
if __name__=='__main__':main()
