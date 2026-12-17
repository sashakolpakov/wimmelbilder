from hashlib import shake_256
from pathlib import Path
from sympy import nextprime,isprime

here=Path(__file__).resolve().parent
with (here/'elliptic-four-curve-planted.tsv').open('x') as panel,(here/'elliptic-four-curve-planted-key.tsv').open('x') as key:
    for bits in (64,128,192):
        raw=shake_256(f'four-curve-weight-one-{bits}-v1'.encode()).digest(bits//8+16)
        p=int(nextprime((1<<(bits-1)) + int.from_bytes(raw,'big')%(1<<(bits-1))))
        while p%5 not in (2,3):
            p=int(nextprime(p))
        M=p**6-1;res=5*pow(p,-1,M)%M
        t=(1<<(bits//2-1))+(int.from_bytes(raw[:bits//16],'big')%(1<<(bits//2-1)))
        while not isprime(t*M+res):
            t+=1
        q=t*M+res
        print(f'w{bits}',p*q,sep='\t',file=panel)
        print(f'w{bits}',p,q,t,sep='\t',file=key)
