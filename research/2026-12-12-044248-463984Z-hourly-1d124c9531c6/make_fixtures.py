"""Generate fixed public moduli and a separate post-search verification key."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

SEED = 'divisor-window-independent-panel-20261212-v1'
PANELS = [(0,40),(1,40),(2,48),(3,48)]

def prime(n):
    out = subprocess.run([shutil.which('gp'),'-fq'], input=f'print(isprime({n}))\n',
                         text=True,capture_output=True,check=True)
    assert not out.stderr and out.stdout.strip() in ('0','1')
    return out.stdout.strip() == '1'

def choose(index,bits,side):
    Y = 1 << (bits//2)
    u,v = (23,25) if side == 'p' else (27,29)
    lo,hi = u*Y//32,v*Y//32
    label = f'{SEED}|{index}|{bits}|{side}'
    digest = hashlib.sha256(label.encode('ascii')).hexdigest()
    start = lo + int(digest,16)%(hi-lo)
    for j in range(hi-lo):
        n = lo + (start-lo+j)%(hi-lo)
        if prime(n):
            return dict(label=label,sha256=digest,interval=[lo,hi],start=start,prime=n)
    raise RuntimeError('empty prescribed prime interval')

def main(folder):
    assert not (folder/'moduli.json').exists()
    keys=[]
    for index,bits in PANELS:
        p,q=choose(index,bits,'p'),choose(index,bits,'q')
        N=p['prime']*q['prime']
        assert p['prime']!=q['prime'] and N.bit_length()==bits
        keys.append(dict(index=index,bits=bits,N=N,p=p,q=q))
    assert len({k['N'] for k in keys})==4
    protected=folder/'verification-key'
    protected.mkdir(exist_ok=True)
    key=json.dumps(keys,indent=2)+'\n'
    (protected/'fixture_verification_key.json').write_text(key)
    public=[dict(index=k['index'],bits=k['bits'],N=k['N']) for k in keys]
    (folder/'moduli.json').write_text(json.dumps(public,indent=2)+'\n')
    print(json.dumps(dict(public=public,key_sha256=hashlib.sha256(key.encode()).hexdigest()),indent=2))

if __name__=='__main__': main(Path(sys.argv[1]))
