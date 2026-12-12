"""Binary Taylor and quotient-ring methods; dense rational checks are separate."""
import json
from math import comb,gcd
from collections import Counter
from flint import fmpq,fmpz_mat,fmpz_mod_poly_ctx

def geom(x,L,D):
    s=x*0; power=s+1
    for bit in bin(L)[2:]:
        s=(s*(power+1))%D; power=power*power%D
        if bit=='1':
            s=(s+power)%D; power=power*x%D
    return s

def marked_polynomial(n,a,x,D,mod):
    L=(n-1)//2
    b=pow(a,L,mod)
    g=geom(x*x*pow(a,-1,mod)%D,L,D)
    return ((1-b)+(a-1)*x*x*pow(a,L-1,mod)*g)%D

def taylor(n,d,b,j=None,a=None):
    mod=n**b; R=fmpz_mod_poly_ctx(mod);x=R.gen(); z=x+1
    s=d*b; trunc=x**(s+1)
    den=R([comb(n-1,i)*pow(i+1,-1,mod) for i in range(s+1)])
    if a is None:
        num=pow(z,n-1-j,trunc)
    else:
        # B(z)=sum_j V[-j]*z^(n-1-j), nonzero at even polynomial degrees only.
        L=(n-1)//2;v0=(1-pow(a,L,mod))%mod
        g=geom(z*z*pow(a,-1,mod)%trunc,L,trunc)
        num=(v0*pow(z,n-1,trunc)+(a-1)*z*pow(a,L-1,mod)*g)%trunc
        assert int(num[0])==0
    series=num*den.inverse_series_trunc(s+1)%trunc
    if a is None:
        return (1+sum(pow(n,k,mod)*int(series[k*d]) for k in range(1,b+1)))%mod
    return sum(pow(n,k-1,mod)*int(series[k*d]) for k in range(1,b+1))%mod

class Quotient:
    def __init__(self,n,d,b):
        self.n=n;self.output=n**b; self.modulus=n**(b+d+1)
        R=fmpz_mod_poly_ctx(self.modulus);self.x=R.gen();self.D=(self.x-1)**d-n
        F=(pow(self.x,n,self.D)-1)%self.D
        columns=[F]
        for j in range(1,d):columns.append(columns[-1]*self.x%self.D)
        self.rows=[[int(col[i]) for col in columns] for i in range(d)]
        det=int(fmpz_mat(self.rows).det())%self.modulus
        self.scale=n**(d+1)
        assert det%self.scale==0 and gcd(n,det//self.scale)==1
        self.invden=pow(det//self.scale,-1,self.output)
        self.d=d
    def read(self,j=None,a=None):
        n=self.n;z=self.x;mod=self.modulus
        if a is None:
            exponent=(-j)%n
            V=n*pow(z,exponent,self.D);v0=n if exponent==0 else 0
        else:
            V=marked_polynomial(n,a,z,self.D,mod)
            v0=1-pow(a,(n-1)//2,mod)
        replacement=[[int(n*V[i])%mod]+self.rows[i][1:] for i in range(self.d)]
        numerator=int(fmpz_mat(replacement).det())%mod
        assert numerator%self.scale==0
        h0=(numerator//self.scale)*self.invden%self.output
        return (-h0-n*v0)*pow(int(self.D[0]),-1,self.output)%self.output

def dense(n,d):
    co=[0]*n
    for k in range(d+1):
        co[k]-=comb(d,k)*(-1)**(d-k)
    co[0]+=n
    mat=fmpz_mat(n,n,[co[(i-j)%n] for i in range(n) for j in range(n)])
    sol=mat.solve(fmpz_mat(n,1,[n]+[0]*(n-1)))
    return [sol[i,0] for i in range(n)]

def reduce(value,mod):
    den=int(value.denom());assert gcd(den,mod)==1
    return int(value.numer())*pow(den,-1,mod)%mod

def main():
    summary=Counter()
    for n,p in [(35,5),(55,5),(77,7),(91,7),(119,7),(143,11),(187,11),(209,11)]:
        for d in range(1,5):
            if p<=d+1:continue
            c=dense(n,d)
            marked={}
            for a in range(n):
                if gcd(a*(a-1),n)!=1:continue
                L=(n-1)//2
                s=c[0]*(1-a**L)
                power=1
                for j in range(1,n,2):
                    s+=c[j]*(a-1)*power;power*=a
                marked[a]=s
            for b in (1,2,4):
                mod=n**b;q=Quotient(n,d,b)
                for j in sorted({0,1,n//2,n-1}):
                    y=q.read(j=j);assert y==reduce(n*c[j],mod)
                    summary['individual quotient checks']+=1
                    if p-1>d*(b+1):
                        assert y==taylor(n,d,b,j=j)
                        summary['individual Taylor checks']+=1
                for a,want in marked.items():
                    y=q.read(a=a)
                    assert y==reduce(want,mod)
                    summary['marked quotient checks']+=1
                    if p-1>d*(b+1):
                        assert y==taylor(n,d,b,a=a)
                        summary['marked Taylor checks']+=1
                    if d==1:
                        assert ((a-1)*y - 2*pow(a,(n+1)//2,n)+a+1)%n==0
                        summary['width-one formula checks']+=1
    maxsize=0;best=[]
    for p in (5,7,11,13,17,19,23,29,31,37,41,43,47,53,59):
        for k in range(p-1):
            S=[a for a in range(1,p) if (2*pow(a,k,p)-a-1)%p==0]
            ratios=[a*pow(b,-1,p)%p for a in S for b in S if a!=b]
            assert len(ratios)==len(set(ratios))<=p-2
            summary['Sidon comparisons']+=1
            if len(S)>maxsize:maxsize=len(S);best=[]
            if len(S)==maxsize:best.append([p,k,S])
    return dict(counts=summary,maximum_Sidon_size=maxsize,maximum_examples=best)

if __name__=='__main__':print(json.dumps(main(),indent=2,sort_keys=True))
