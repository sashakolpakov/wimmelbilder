"""Modulus-only powered-rank section on one elliptic two-torsion fibre."""
from hashlib import shake_256
from math import gcd, lcm
import json
import sys
from time import process_time
from flint import fmpz, fmpz_mod_poly_ctx

BOUND = lcm(*range(1,4097))


def discriminant(a):
    return 27*(4-a*a)


def select(n):
    for a in range(1,66):
        if any(x*x*x-3*x+a==0 for x in range(-7,8)):
            continue
        delta=discriminant(a)
        g=gcd(n,delta)
        if 1<g<n:
            return None,g
        if g==1 and fmpz(delta).jacobi(n)==-1:
            return a,1
    return None,1


def norm3(z,a):
    v,b,c=z
    gap=v+3*c
    return v*(gap*gap-b*(3*b-a*c))+a*c*(b*gap-c*(3*b-a*c))-a*b*(b*b-c*gap)


def powers(base,modulus,n):
    low=pow(base,BOUND,modulus)
    minus=pow(low,n-1,modulus)
    plus=(minus*((low*low)%modulus))%modulus
    return [low,minus,plus]


def run(n):
    start=process_time()
    def done(row):
        row['cpu_s']=process_time()-start
        return row
    a,g=select(n)
    ans=dict(n=str(n),a=a,setup_gcd=str(g),cub=[],quadratic=[])
    if a is None:
        return done(ans)
    delta=discriminant(a)
    ring=fmpz_mod_poly_ctx(n)
    x=ring.gen()
    data=shake_256(f"cubic-cayley-v1/{n}".encode()).digest((n.bit_length()+71)//8)
    c=int.from_bytes(data,'big')%n
    ans['center']=str(c)
    f=lambda u: u*u*u-3*u+a
    cub_guards=[gcd(n,x0) for x0 in (2*c,f(c),f(-c))]
    tan_guard=gcd(n,c*c-delta)
    ans.update(cubic_guards=list(map(str,cub_guards)),quadratic_guard=str(tan_guard))
    if all(g==1 for g in cub_guards):
        mod=x**3-3*x+a
        # (c-X)(X²+cX+c²−3)=f(c) in the cubic algebra.
        base=(c+x)*(x*x+c*x+c*c-3)*pow(f(c),-1,n)%mod
        cub_start=process_time()
        for value in powers(base,mod,n):
            zv=tuple(int(value[i]) for i in range(3))
            z2=value*value%mod
            det=(zv[1]*int(z2[2])-zv[2]*int(z2[1]))%n
            ends=[gcd(n,norm3((zv[0]-dst,zv[1],zv[2]),a)) for dst in (-1,1)]
            ans['cub'].append(dict(z=list(map(str,zv)),det=str(det),rank2=str(gcd(n,det)),
                                   rank1=str(gcd(n,zv[1],zv[2])),ends=list(map(str,ends))))
        ans['cubic_cpu']=process_time()-cub_start
    if gcd(n,2*c)==tan_guard==1:
        tor_start=process_time()
        mod=x*x-delta
        base=(c+x)**2*pow(c*c-delta,-1,n)%mod
        for value in powers(base,mod,n):
            a0=int(value[0])
            assert (a0*a0-delta*int(value[1])**2)%n==1%n
            ans['quadratic'].append(dict(trace=str(2*a0%n),ends=[str(gcd(n,2*a0-2*t)) for t in (-1,1)]))
        ans['quadratic_cpu']=process_time()-tor_start
    return done(ans)


if __name__=='__main__':
    n=int(sys.argv[1])
    if n<3 or not n%2:
        raise ValueError('expected odd n')
    print(json.dumps(run(n),separators=(',',':')))
