"""Dense finite cyclic resolvent solver followed by separate native grading."""
from collections import Counter
from math import gcd,isqrt
import json
from flint import fmpz_mat,fmpz_poly,nmod_poly

def projector(n):
    modulus=n*n
    x=nmod_poly([0,1],modulus)
    cyclic=x**n-1
    M=1<<(modulus-1).bit_length()
    a=(n-pow(x-1,M,cyclic))%cyclic
    matrix=fmpz_mat(n,n,[int(a[(i-j)%n]) for i in range(n) for j in range(n)])
    rhs=fmpz_mat(n,1,[n]+[0]*(n-1))
    solution=matrix.solve(rhs)
    c=[]
    for i in range(n):
        den=int(solution[i,0].denom())
        assert gcd(den,n)==1
        c.append(int(solution[i,0].numer())*pow(den,-1,n)%n)
    return M,c

def branch(n,c,A):
    def add(v,w):return (v[0]+w[0])%n,(v[1]+w[1])%n
    def neg(v):return (-v[0])%n,(-v[1])%n
    def mul(v,w):return (v[0]*w[0]+A*v[1]*w[1])%n,(v[0]*w[1]+v[1]*w[0])%n
    one=(1,0);t=(0,1);z=one;C=(0,0)
    for ci in c:
        C=add(C,mul((ci,0),z))
        z=mul(z,t)
    bar=(C[0],-C[1])
    diff=add(mul(mul(add(t,neg(one)),add(z,one)),C),
             neg(mul(mul(add(t,one),add(z,neg(one))),bar)))
    return gcd(n,diff[0]**2-A*diff[1]**2)

def main():
    fixtures={15:[(3,1),(5,1)],21:[(3,1),(7,1)],25:[(5,2)],
              35:[(5,1),(7,1)],45:[(3,2),(5,1)],55:[(5,1),(11,1)],
              63:[(3,2),(7,1)],75:[(3,1),(5,2)],77:[(7,1),(11,1)],133:[(7,1),(19,1)]}
    counts=Counter();rows=[]
    for n,fac in fixtures.items():
        M,c=projector(n)
        for p,a in fac:
            h=p**a;m=n//h
            for j,actual in enumerate(c):
                assert actual%h==(pow(m,-1,h) if j%h==0 else 0)
                counts['native coefficient checks']+=1
        if len(fac)==2 and all(a==1 for _,a in fac):
            total=pow(c[0],-1,n);delta=isqrt(total*total-4*n)
            assert ((total-delta)//2)*((total+delta)//2)==n and (total-delta)//2>1
            counts['semiprime constant-coefficient splits']+=1
        raw=Counter()
        for A in range(1,n):
            if gcd(A*(A-1),n)!=1:continue
            g=branch(n,c,A)
            for p,a in fac:
                positive=a%2==0 or pow(A,(p-1)//2,p)==1
                assert (g%p==0)==positive
            tag='proper split' if 1<g<n else 'total gcd' if g==n else 'unit gcd'
            raw[tag]+=1;counts['weighted '+tag]+=1
        rows.append(dict(n=n,exponent=M,constant=c[0],branches=dict(raw)))
    X=fmpz_poly([0,1])
    for n in (15,21,35):
        A=(1+X)**n-1
        for M in list(range(1,13))+[n]:
            R=int(A.resultant(X**M-n))
            for p,a in fixtures[n]:
                v=0;t=R
                while t%p==0:v+=1;t//=p
                target=min(M+1,p)+int(M==p-1 and n//p%p==p-1)
                assert v==target
                counts['raw norm valuations']+=1
                if v>min(M+1,p):counts['exceptional ties']+=1
    return dict(counts=counts,rows=rows)

if __name__=='__main__':print(json.dumps(main(),indent=2,sort_keys=True))
