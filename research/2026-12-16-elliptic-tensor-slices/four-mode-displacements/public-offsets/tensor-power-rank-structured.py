"""Generate the separately graded positive controls, without selection on solver performance."""
from pathlib import Path
from hashlib import sha256
from flint import fmpz

here=Path(__file__).resolve().parent
with (here/'tensor-power-rank-structured.tsv').open('x') as panel, (here/'tensor-power-rank-structured-key.tsv').open('x') as keys:
    for bits in (80,142,201):
        seed=sha256(f'native-rank-v1/{bits}'.encode()).digest()
        prime=(1<<(bits-1)) | int.from_bytes(seed,'big')%(1<<(bits-1)) | 1
        while not fmpz(prime).is_probable_prime():
            prime+=2
        t=32768+int.from_bytes(seed[:2],'big')%32768
        while not fmpz(t*(prime**6-1)+1).is_probable_prime():
            t+=1
        partner=t*(prime**6-1)+1
        assert prime.bit_length()==bits
        panel.write(f'c{bits}\t{prime*partner}\n')
        keys.write(f'c{bits}\t{prime}\t{partner}\n')
