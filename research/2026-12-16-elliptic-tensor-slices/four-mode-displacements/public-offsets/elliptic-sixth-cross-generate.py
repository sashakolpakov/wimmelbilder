from pathlib import Path
from hashlib import shake_256
from flint import fmpz

folder=Path(__file__).resolve().parent
with (folder/'elliptic-sixth-cross-constructed.tsv').open('x') as panel,(folder/'elliptic-sixth-cross-constructed-key.tsv').open('x') as key:
    for a,bits in enumerate((128,256,384),1):
        stream=shake_256(f'sextic-cross-v1/{bits}'.encode()).digest(bits//4)
        p=(1<<(bits-1)) | (int.from_bytes(stream[:bits//8],'big')%(1<<(bits-1))) | 1
        while p%7 not in (3,5) or not fmpz(p).is_probable_prime():
            p+=2
        M=p*p-p+1
        t=(1<<(bits//2-1)) | int.from_bytes(stream[bits//8:],'big')%(1<<(bits//2-1))
        rem=pow(p,a,M)
        while not fmpz(t*M+rem).is_probable_prime():
            t+=1
        q=t*M+rem
        panel.write(f'cross-{bits}\t{p*q}\n')
        key.write(f'cross-{bits}\t{p}\t{q}\t{a}\t{t}\n')
