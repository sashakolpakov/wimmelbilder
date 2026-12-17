"""One written-total predictor and a blind gcd test of its mixed frequencies."""
import hashlib
import json
import math
import sys
from pathlib import Path
from runpy import run_path
from time import monotonic,process_time
from flint import fmpz,fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
EC=run_path(str(HERE/'cm-gaussian-square-hard.py'))
GROUP=EC['GEOMETRY']
CLOCK=EC['CLOCK']
K=4095
COUNT=2048
DOMAIN='two-tangent-written-total-carry-v1'


def origin(n,i):
    nbytes=(n.bit_length()+7)//8
    full=1<<(8*nbytes)
    cutoff=full-full%n
    nonce=0
    while True:
        key=f'{DOMAIN}|{n}|{i}|{nonce}'.encode('ascii')
        z=int.from_bytes(hashlib.shake_256(key).digest(nbytes),'big')
        if z<cutoff: return z%n
        nonce+=1


def forecaster(n,slopes,intercepts,e):
    halves=[2*((m*e+b)%n)<n for m,b in zip(slopes,intercepts)]
    return int(halves[0]==halves[1])


def run(n):
    r=dict(n=str(n),K=K,B1=2048,curves=[],guards={},mixed={},factors=[])
    def guard(key,d):
        g=math.gcd(n,d)
        r['guards'][key]=str(g)
        if 1<g<n:
            assert n%g==0
            r['factors'].append(str(g))
        return g
    if guard('bad_primes',2*17*23)!=1: return r,None
    if guard('scalar_axes',math.factorial(K))!=1: return r,None
    slopes=[];intercepts=[]
    try:
        for j,(a,b,x,y) in enumerate(((-1156,0,-16,120),(-1,1,0,1))):
            point=GROUP['scale']((fmpz(x%n),fmpz(y)),CLOCK,(fmpz(0),fmpz(a),fmpz(b)),fmpz(n))
            if point is None:
                r['identity_curve']=j
                return r,None
            X,Y=map(int,point)
            assert (Y**2-X**3-a*X-b)%n==0
            if guard(f'denominator_{j}',2*Y)!=1: return r,None
            m=(3*X*X+a)*pow(2*Y,-1,n)%n
            c=(Y-m*X)%n
            guard(f'slope_{j}',m)
            r['curves'].append(dict(a=a,b=b,xP=x,yP=y,x_MP=str(X),y_MP=str(Y),m=str(m),intercept=str(c)))
            slopes.append(m);intercepts.append(c)
    except GROUP['Guard'] as exc:
        assert 1<guard('point_arithmetic',int(exc.args[0]))<n
        return r,None
    # Each +/- class is evaluated once up to simultaneous negation.
    m0,m1=slopes
    ring=fmpz_mod_poly_ctx(n)
    right=[v*m1%n for v in range(1,K+1)]
    poly=GROUP['product']([ring([-x,1]) for x in right])
    for sign in (1,-1):
        left=[(-sign*u*m0)%n for u in range(1,K+1)]
        values=poly.multipoint_evaluate(left)
        prod=fmpz(1);mod=fmpz(n)
        for value in values: prod=prod*int(value)%mod
        g=math.gcd(int(prod),n)
        scan=dict(gcd=str(g),pairs=K*K,zero_residues=0,proper=[])
        if g!=1:
            for u,(h,value) in enumerate(zip(left,values),1):
                if math.gcd(int(value),n)==1: continue
                for v,k in enumerate(right,1):
                    factor=math.gcd(h-k,n)
                    if factor==n:
                        scan['zero_residues']+=1
                    elif factor>1:
                        assert 1<factor<n and n%factor==0
                        scan['proper'].append(dict(u=u,v=v,sign=sign,factor=str(factor)))
                        r['factors'].append(str(factor))
        r['mixed'][str(sign)]=scan
    predictor=[forecaster(n,slopes,intercepts,origin(n,i)) for i in range(COUNT)]
    bits=bytes(sum(predictor[i+j]<<j for j in range(8)) for i in range(0,COUNT,8))
    forecast=dict(n=str(n),domain=DOMAIN,COUNT=COUNT,encoding='little bit first within each byte',predicted_carry_one_hex=bits.hex(),positive=sum(predictor))
    return r,forecast


if __name__=='__main__':
    for line in sys.stdin:
        cpu,wall=process_time(),monotonic()
        r,f=run(int(line))
        r.update(cpu_s=process_time()-cpu,wall_s=monotonic()-wall)
        print(json.dumps({'discovery':r,'forecast':f},separators=(',',':')),flush=True)
