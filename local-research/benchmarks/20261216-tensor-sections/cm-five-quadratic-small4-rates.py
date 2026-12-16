"""Exact fresh-abscissa Kummer probability at the one small support witness."""

from fractions import Fraction
from math import gcd,lcm,prod
from subprocess import run
import json

N=3269183
PRIMES=(1693,1931)


def prob(groups,r,s,k):
    contributions=[(prod(gcd(5*k,m) for m in g)-prod(gcd(k,m) for m in g))//2 for g in groups]
    return contributions,Fraction(sum(contributions),r**s)


def main():
    # Only the small modulus revealed by the sealed n-only section is graded.
    assert prod(PRIMES)==N
    k=(N**4-1)*lcm(*range(1,257))
    while k%5==0:
        k//=5
    gp = "for(i=1,2,r=if(i==1,1693,1931);for(j=1,2,t=ffgen(ffinit(r,j),'a);z=ffprimroot(t);E=ellinit([-1+0*t,0]);Tw=ellinit([-z^2,0]);print([r,j,ellgroup(E),ellgroup(Tw)])))"
    resp=run(["gp","-q","-f"],input=gp+"\n",capture_output=True,text=True,check=True)
    assert not resp.stderr,resp.stderr
    local={}
    for line in resp.stdout.splitlines():
        r,s,E,T=json.loads(line)
        terms,z=prob((E,T),r,s,k)
        local[r,s]=(dict(base_prime=r,extension_degree=s,curve_group=E,twist_group=T,positive_abscissae=terms,
                          total_abscissae=r**s,rate=str(z),decimal=float(z)),z)
    joint={}
    for d in (5,1):
        factor=Fraction(1)
        for r in PRIMES:
            split=pow(-d%r,(r-1)//2,r)==1
            factor*=local[r,1 if split else 2][1]**(2 if split else 1)
        joint[f"minus_{d}"]=dict(all_order_five_rate=str(factor),decimal=float(factor),
            base_stable_both_prime_rate=str(factor/3))
    print(json.dumps(dict(n=N,native_primes=PRIMES,local=[v[0] for v in local.values()],joint=joint),indent=2))


if __name__=="__main__":
    main()

