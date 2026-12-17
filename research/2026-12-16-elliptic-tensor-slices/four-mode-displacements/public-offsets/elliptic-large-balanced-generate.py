"""Deterministic independently sampled candidate primes, with no curve or order filter."""
from hashlib import shake_256
from math import isqrt
from pathlib import Path
from flint import fmpz
import os
import json
import subprocess
import sys

here=Path(__file__).resolve().parent
panel=here/'elliptic-large-balanced.tsv'
grade=here/'elliptic-large-balanced-key.tsv'


def sample(lo,hi,tag):
    # Rejection of out-of-range hashes avoids a residue bias.
    start=lo|1
    count=(hi-start)//2+1
    size=(count.bit_length()+7)//8
    limit=256**size
    cutoff=limit-limit%count
    i=0
    while True:
        z=int.from_bytes(shake_256(f'elliptic-balanced-hard-sizes-v1/{tag}/{i}'.encode()).digest(size),'big')
        i+=1
        if z<cutoff:
            p=start+2*(z%count)
            if fmpz(p).is_probable_prime():
                return p


if sys.argv[1]=='generate':
    assert not panel.exists()
    tmp=panel.with_suffix('.pending')
    with tmp.open('x') as out, grade.open('x') as key:
        for line in (here/'user-rsa-28-decimals.tsv').read_text().splitlines():
            ident,n=line.split()
            bits=int(n).bit_length()
            size=isqrt(1<<(bits-1))
            p=sample(size*90//100,size*104//100,f'{ident}/p')
            q=sample(size*126//100,size*160//100,f'{ident}/q')
            assert (p*q).bit_length()==bits and 6*p<=5*q and 5*q<=9*p
            name=f'balanced-{ident}'
            out.write(f'{name}\t{p*q}\n')
            key.write(f'{name}\t{p}\t{q}\n')
    os.replace(tmp,panel)
elif sys.argv[1]=='prove':
    rows=[]
    for line in grade.read_text().splitlines():
        name,p,q=line.split()
        res=subprocess.run(['gp','-fq','-s','256M'],input=f'print(isprime({p})," ",isprime({q}))\n',text=True,capture_output=True,check=True)
        assert res.stdout.strip()=='1 1',res.stderr
        rows.append({'id':name,'p_bits':int(p).bit_length(),'q_bits':int(q).bit_length(),'PARI_isprime':[1,1]})
    (here/'elliptic-large-balanced-primality.json').write_text(json.dumps(rows,indent=1)+'\n')
else:
    raise ValueError('generate or prove')
