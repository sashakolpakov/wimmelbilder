from check import Quotient,taylor
from collections import Counter
from hashlib import sha256
import json
from math import gcd
from flint import fmpz_mod_poly_ctx

def grade(c,n,d,a,y,factors):
    observed=0;native=0
    for p in factors:
        h=p;m=n//p
        target=(1-pow(a,(h-1)//2,p))*pow(m,-1,p)%p
        c['local exact values']+=int(y%p==target)
        c['local zero agreements']+=int((not y%p)==(not target))
        c['local comparisons']+=1
        observed+=int(y%p==0);native+=int(target==0)
    g=gcd(n,y)
    c['proper gcds']+=int(1<g<n);c['total gcds']+=int(g==n)
    c['unit gcds']+=int(g==1);c['mixed sign targets']+=int(native==1)
    c['mixed targets split by gcd']+=int(native==1 and 1<g<n)
    c['addresses']+=1

def closed(n,d,a,p):
    R=fmpz_mod_poly_ctx(p);X=R.gen();z=1+X
    J=R([(-1)**i*pow(i+1,-1,p) for i in range(d)])
    H=(z*J).inverse_series_trunc(d)
    b=pow(a,(n-1)//2,p)
    num=(1-a*b)*z+a*(1-b)
    inv=(z*z-a).inverse_series_trunc(d)
    return int((H*num*inv)[d-1])

def main():
    small=Counter();large=Counter();rows=[];digest=sha256()
    for p,q in ((5,7),(5,11),(7,11),(7,13),(7,17),(11,13),(11,17),(11,19)):
        n=p*q
        for d in range(1,5):
            if p<=2*d+1:continue
            op=Quotient(n,d,1)
            for a in range(n):
                if gcd(a*(a-1),n)!=1:continue
                y=op.read(a=a)
                assert all(y%r==closed(n,d,a,r) for r in (p,q))
                grade(small,n,d,a,y,(p,q))
    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    assert n.bit_length()==239
    for d in (1,2,4,6):
        op=Quotient(n,d,2)
        for a in (2,3,5,7,11,13,17,19):
            assert gcd(a*(a-1),n)==1
            y=op.read(a=a)
            assert y==taylor(n,d,2,a=a)
            assert all(y%r==closed(n,d,a,r) for r in (p,q))
            grade(large,n,d,a,y,(p,q))
            digest.update(('%d %d %d\n'%(d,a,y)).encode())
            rows.append([d,a,gcd(y,n)])
    return dict(small=small,large=large,large_modulus=str(n),large_rows=rows,large_digest=digest.hexdigest())

if __name__=='__main__':print(json.dumps(main(),indent=2,sort_keys=True))
