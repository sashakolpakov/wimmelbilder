"""Construct the prespecified balanced products and a separate verification key."""
import hashlib
import json
from pathlib import Path
from sympy import isprime

SEED = 'native-3adic-complement-pairing-v1-20261212'


def main(root):
    assert not (root / 'fixtures.json').exists()
    key = []
    public = []
    for index in range(8):
        bits = 40 if index < 4 else 48
        width = 1 << (bits // 2)
        row = {'index': index, 'bits': bits}
        for side, lows, highs in [('p',23,25), ('q',27,29)]:
            lo, hi = width*lows//32, width*highs//32
            label = f'{SEED}|{index}|{bits}|{side}'
            digest = hashlib.sha256(label.encode('ascii')).hexdigest()
            begin = lo + int(digest, 16) % (hi-lo)
            prime = next(lo+(begin-lo+j)%(hi-lo) for j in range(hi-lo)
                         if isprime(lo+(begin-lo+j)%(hi-lo)))
            row[side] = {'prime': prime, 'interval': [lo,hi], 'start': begin, 'label': label, 'sha256': digest}
        row['N'] = row['p']['prime'] * row['q']['prime']
        assert row['N'].bit_length()==bits and row['N']%2 and row['N']%3
        key.append(row)
        public.append({name:row[name] for name in ('index','bits','N')})
    (root / 'verification-key').mkdir(exist_ok=True)
    path = root / 'verification-key/factors.json'
    path.write_text(json.dumps(key,indent=2)+'\n')
    (root / 'fixtures.json').write_text(json.dumps(public,indent=2)+'\n')
    print(json.dumps({'protocol_sha256':hashlib.sha256((root/'protocol.txt').read_bytes()).hexdigest(),
                      'public_sha256':hashlib.sha256((root/'fixtures.json').read_bytes()).hexdigest(),
                      'key_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}))


if __name__=='__main__':
    main(Path(__file__).resolve().parent)
