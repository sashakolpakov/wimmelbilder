"""Independent fixed positive-control census. Accept inputs by primality alone."""
from hashlib import shake_256
from pathlib import Path
from sympy import nextprime

here=Path(__file__).resolve().parent
with (here/'elliptic-four-curve-small.tsv').open('x') as nums, (here/'elliptic-four-curve-small-key.tsv').open('x') as keys:
    seen=set()
    for bits in (8,10):
        for index in range(64):
            ps=[]
            for lane in ('p','q'):
                for retry in range(1000):
                    word=shake_256(f'four-curve-regular-positive-v1|{bits}|{index}|{lane}|{retry}'.encode())
                    low=1<<(bits-1)
                    val=low+(int.from_bytes(word.digest(4),'big')%low)
                    p=int(nextprime(val-1))
                    if p>=2*low or p in ps or (ps and p*ps[0] in seen):continue
                    ps.append(p);break
            p,q=ps; n=p*q
            seen.add(n)
            print(f'c{bits}-{index:02d}',n,sep='\t',file=nums)
            print(f'c{bits}-{index:02d}',p,q,sep='\t',file=keys)
