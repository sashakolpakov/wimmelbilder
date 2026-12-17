"""Prime-order-only selective control generation, with keys kept outside the solver input."""
from hashlib import shake_256
from pathlib import Path
from flint import fmpz,fmpz_poly

here=Path(__file__).resolve().parent
phi=fmpz_poly.cyclotomic(30)
with (here/'elliptic-thirty-constructed.tsv').open('x') as panel, (here/'elliptic-thirty-constructed-key.tsv').open('x') as key:
    for bits in (64,112):
        seed=shake_256(f'three-elliptic-v1/{bits}'.encode()).digest(bits//4)
        p=(1<<(bits-1)) | int.from_bytes(seed[:bits//8],'big')%(1<<(bits-1)) | 1
        while p%7 not in (3,5) or p%11 in (0,1,10) or not fmpz(p).is_probable_prime():
            p+=2
        t=(1<<(bits//2-1)) | int.from_bytes(seed[bits//8:],'big')%(1<<(bits//2-1))
        M=int(phi(p))
        while not fmpz(t*M+p).is_probable_prime():
            t+=1
        q=t*M+p
        panel.write(f'phi30-{bits}\t{p*q}\n')
        key.write(f'phi30-{bits}\t{p}\t{q}\t{t}\n')
