"""Repeat the paired Fejer receiver using the XOR of native half labels."""
from hashlib import sha256, shake_256
import json
from math import gcd
from pathlib import Path
from time import perf_counter

from flint import fmpz
import numpy as np

HERE=Path(__file__).resolve().parent
PAIRS=32768


def first_prime(axis, skip=0):
    for c in range(100000):
        seed=f"paired-half-xor-v1|{axis}|{c}".encode()
        value=(1<<27)+1+2*(int.from_bytes(shake_256(seed).digest(4),"big") % (1<<26))
        if value!=skip and fmpz(value).is_prime():
            return value,c
    raise ArithmeticError("Prime stream exhausted")


class HalfXor:
    def __init__(self,p,q):
        self.p,self.q=p,q
        self.q_inverse=pow(q,-1,p)
        self.p_inverse=pow(p,-1,q)

    def __call__(self,R):
        i=((R%self.p)*self.q_inverse)%self.p
        j=((R%self.q)*self.p_inverse)%self.q
        return ((2*i)//self.p) ^ ((2*j)//self.q)


def decode(n, half_xor):
    rng=np.random.default_rng(94271465)
    K=2
    active=[0,1]
    levels=[]
    while True:
        e0=rng.integers(n,size=PAIRS)
        U,V=rng.integers(K,size=(2,PAIRS))
        shift=U-V
        e1=(e0+shift)%n
        def score(e):
            R=(e+(e%2)*n)//2
            bit=half_xor(R)
            carry=bit ^ ((2*R)//n)
            return carry+e/n-1, int(bit.sum())
        left,x0=score(e0)
        right,x1=score(e1)
        product=left*right
        kept=[]
        for v in active:
            # K divides 2^64, so the low bits survive signed int64 wrap.
            theta=np.bitwise_and(shift*v,K-1)*(2*np.pi/K)
            avg=float(np.mean(product*np.cos(theta)))
            if avg>=0.005:
                kept.append((v,avg))
        levels.append(dict(K=K,tested=len(active),kept=kept,xor_plus_counts=[x0,x1]))
        if len(kept)>96 or K>=4*n:
            break
        K*=2
        active=sorted({(2*v+j)%K for v,_ in kept for j in (-1,0,1)})
    stopped=len(kept)>96
    final=[]
    if not stopped:
        for v,_ in kept:
            h=((2*n*v+K)//(2*K))%n
            g=gcd(n,h)
            final.append(dict(v=v,h=h,gcd=g))
    return dict(levels=levels, comparison_bits=2*PAIRS*len(levels),nodes_tested=sum(x["tested"] for x in levels),
                max_survivors=max(len(x["kept"]) for x in levels),aborted=stopped,
                terminal=final,proper_divisors=sorted({x['gcd'] for x in final if 1<x['gcd']<n}))


def main():
    p,pc=first_prime('p')
    q,qc=first_prime('q',p)
    n=p*q
    source=HalfXor(p,q)
    # Independent finite audit against the integer CRT projection formula.
    P=q*pow(q,-1,p)
    Q=p*pow(p,-1,q)
    for k in range(200):
        e=int.from_bytes(shake_256(f'half-audit-{k}'.encode()).digest(8),'big')%n
        R=e*pow(2,-1,n)%n
        printed=int(source(np.int64(R)))
        assert printed ^ (2*R//n)==((P*e)%n+(Q*e)%n-e)//n
    donor=np.random.default_rng(102585131)
    start=perf_counter()
    arms={"linked":decode(n,source),
          "independent":decode(n,lambda R:source(donor.integers(n,size=len(R))))}
    for r in arms.values():
        assert all(n%g==0 for g in r['proper_divisors'])
    protocol_hash=sha256((HERE/'paired-half-xor-protocol.md').read_bytes()).hexdigest()
    out=dict(n=n,p=p,q=q,prime_counters=[pc,qc],D=2,pairs_per_level=PAIRS,
             audit_queries=200,protocol_sha256=protocol_hash,arms=arms,runtime_seconds=perf_counter()-start)
    (HERE/'paired-half-xor-check.json').write_text(json.dumps(out,indent=2)+'\n')
    for name,row in arms.items():
        print(n,p,q,name,row['comparison_bits'],row['nodes_tested'],row['max_survivors'],row['terminal'])


if __name__=='__main__':
    main()
