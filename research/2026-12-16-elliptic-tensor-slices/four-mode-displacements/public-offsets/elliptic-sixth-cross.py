from fractions import Fraction
from hashlib import sha256
from math import gcd
from pathlib import Path
import argparse
import json
import time
from flint import fmpq_poly, fmpz_poly, fmpz_mod_poly_ctx

T=fmpq_poly([0,1])
PHI=sum((T**i for i in range(7)),fmpq_poly([]))
INTEGRAL_PHI=fmpz_poly([1]*7)


def conjugate(a,j):
    return a(T**j)%PHI


def quotient(a,b):
    g,s,_=b.xgcd(PHI)
    assert g==1
    return (a*s)%PHI


X=(T+T**2+T**4-T**3-T**5-T**6)%PHI
Y=(T+T**6)%PHI
assert (X**2+7)%PHI==0 and (Y**3+Y**2-2*Y-1)%PHI==0
Z=1+X+Y
num=Z*conjugate(Z,5)
den=conjugate(Z,6)*conjugate(Z,2)
W=quotient(num,den)
WORDS={'cross':W,'quadratic':quotient(1+X,1-X),'cubic':quotient(1+Y,1+conjugate(Y,2))}
assert (W**14)%PHI!=1
TABLE={name:[list(conjugate(w,j).coeffs()) for j in range(1,7)] for name,w in WORDS.items()}
# For the cross-ratio both norms are one as cyclotomic identities.
assert (W*conjugate(W,6))%PHI==1 and (W*conjugate(W,2)*conjugate(W,4))%PHI==1


def detect(delta, n):
    v=list(map(int,delta.coeffs()))
    content=gcd(n,*v)
    res=int(INTEGRAL_PHI.resultant(fmpz_poly(v)))
    return (str(content),str(gcd(res,n)))


def run(name,n):
    tick=time.process_time()
    ctx=fmpz_mod_poly_ctx(n)
    mod=ctx([1]*7)
    guards={7,2}
    # Nonunit values of the original numerators or denominators change the local section.
    for el in (num,den,1+X,1-X,1+Y,1+conjugate(Y,2)):
        iz=[int(v) for v in (el%PHI).coeffs()]
        guards.add(abs(int(INTEGRAL_PHI.resultant(fmpz_poly(iz)))))
    for forms in TABLE.values():
        for coef in forms:
            guards.update(int(u.q) for u in coef)
    hit=[gcd(n,b) for b in guards if gcd(n,b)>1]
    if hit:
        return dict(id=name,n=str(n),guards=list(map(str,hit)),cpu_s=time.process_time()-tick)
    outcome={}
    for method,forms in TABLE.items():
        coeff=[[int(u.p)*pow(int(u.q),-1,n)%n for u in coef] for coef in forms]
        base=ctx(coeff[0])
        value=base.pow_mod(n,mod)
        outcome[method]=[detect(value-ctx(other),n) for other in coeff]
        if method=='cross':
            outcome['full_order']=detect(base.pow_mod(n**6-1,mod)-1,n)
    outcome['scalar']=[str(gcd(pow(2,e,n)-1,n)) for e in (n-1,n+1,n**6-1)]
    return dict(id=name,n=str(n),tests=outcome,cpu_s=round(time.process_time()-tick,6))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('panel',type=Path)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    with args.out.open('x') as out:
        for line in args.panel.read_text().splitlines():
            label,n=line.split()
            out.write(json.dumps(run(label,int(n)))+'\n')
            out.flush()
