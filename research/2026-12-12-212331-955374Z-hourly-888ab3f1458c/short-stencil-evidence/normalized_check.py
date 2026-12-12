from check import Quotient, geom, marked_polynomial
from collections import Counter
from hashlib import sha256
from math import gcd
import json
from flint import fmpz_mod_poly_ctx

class Normalized:
    def __init__(self,n,d,B):
        self.n=n; self.d=d; self.mod=n**B; self.extra=self.mod*n
        self.R=fmpz_mod_poly_ctx(self.mod); self.high=fmpz_mod_poly_ctx(self.extra)
        self.t=self.R.gen(); v=self.high.gen()
        self.D=self.t**d-n; self.Dv=v**d-n; self.X=1+v
        W=geom(self.X,n,self.Dv)
        coeffs=[int(W[i]) for i in range(d)]
        assert all(c%n==0 for c in coeffs)
        U=self.R([c//n for c in coeffs])
        scalar=pow(int(U[0]),-1,self.mod)
        self.inv=scalar*geom(1-scalar*U,d*B,self.D)%self.D
        assert self.inv*U%self.D==1
    def read(self,j=None,a=None):
        n=self.n;d=self.d
        if a is None:
            e=(-j)%n
            divided=self.t**(d-1)*pow(1+self.t,e,self.D)%self.D
            v0=n if e==0 else 0
        else:
            V=marked_polynomial(n,a,self.X,self.Dv,self.extra)
            assert int(V[0])%n==0
            divided=self.R([int(V[i]) for i in range(1,d)]+[int(V[0])//n])
            v0=1-pow(a,(n-1)//2,self.mod)
        H=self.inv*divided%self.D
        at_zero=sum(int(H[i])*(-1)**i for i in range(d))
        return (-at_zero-n*v0)*pow((-1)**d-n,-1,self.mod)%self.mod

def main():
    c=Counter();digest=sha256()
    for n,p in ((35,5),(55,5),(77,7),(91,7),(119,7),(143,11),(187,11),(209,11)):
        for d in range(1,5):
            if p<=d+1:continue
            for B in (1,2,4):
                normalized=Normalized(n,d,B);q=Quotient(n,d,B)
                for j in sorted({0,1,n//2,n-1}):
                    assert q.read(j=j)==normalized.read(j=j)
                    c['small positions']+=1
                for a in range(n):
                    if gcd(a*(a-1),n)!=1:continue
                    assert q.read(a=a)==normalized.read(a=a)
                    c['small marked addresses']+=1
    n=662567649291894123593736562778652219327064249535459777947332706732860013
    for d in (1,2,4,6):
        normalized=Normalized(n,d,2);q=Quotient(n,d,2)
        for a in (2,3,5,7,11,13,17,19):
            y=normalized.read(a=a);assert q.read(a=a)==y
            digest.update(('%d %d %d\n'%(d,a,y)).encode())
            c['239-bit marked addresses']+=1
        for i in range(0,226,25):
            j=(2**i+17)%n
            assert q.read(j=j)==normalized.read(j=j)
            c['239-bit positions']+=1
    return dict(checks=c,large_marked_digest=digest.hexdigest())

if __name__=='__main__':print(json.dumps(main(),indent=2,sort_keys=True))
