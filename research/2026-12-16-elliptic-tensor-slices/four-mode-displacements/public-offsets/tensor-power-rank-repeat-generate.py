from hashlib import sha256
from pathlib import Path
from sympy import nextprime

here = Path(__file__).resolve().parent
def prime(bits, row, role):
    counter = 0
    while True:
        label = f'tensor-power-rank-repeat-v1/{bits}/{row}/{role}/{counter}'.encode()
        stream = b''.join(sha256(label + bytes([j])).digest() for j in range((bits+255)//256))
        sample = int.from_bytes(stream,'big') % (1 << (bits-1))
        candidate = (1 << (bits-1)) | sample | 1
        p = int(nextprime(candidate-1))
        if p.bit_length()==bits:
            return p
        counter += 1

with (here/'tensor-power-rank-repeat.tsv').open('x') as panel, (here/'tensor-power-rank-repeat-grade.tsv').open('x') as key:
    for bits in (12,16,24,64,256,512):
        for i in range(16):
            p = prime(bits,i,'p')
            q = prime(bits,i,'q')
            if p==q:
                q=prime(bits,i,'q-repeat')
            assert p != q
            label=f'b{bits}-{i:02d}'
            panel.write(f'{label}\t{p*q}\n')
            key.write(f'{label}\t{p}\t{q}\n')
