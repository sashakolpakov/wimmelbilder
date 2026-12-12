"""Create the modulus-only holdout file and the separate factor verification key."""
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path


def certified_prime(n):
    expr=f'print(isprime({n}))\n'
    r=subprocess.run([shutil.which('gp'),'-fq'],input=expr,text=True,capture_output=True,check=True)
    assert r.stdout.strip() in {'0','1'} and not r.stderr
    return r.stdout.strip()=='1'


def select(bits,side):
    Y=1<<(bits//2)
    lo,hi=((23,25) if side=='p' else (27,29))
    lo,hi=lo*Y//32,hi*Y//32
    label=f'all-sheet-conic-holdout-v1|{bits}|{side}'
    hx=hashlib.sha256(label.encode('ascii')).hexdigest()
    first=lo+int(hx,16)%(hi-lo)
    for i in range(hi-lo):
        cand=lo+(first-lo+i)%(hi-lo)
        if certified_prime(cand):
            return {'label':label,'digest':hx,'interval':[lo,hi],'start':first,'prime':cand}
    raise RuntimeError('no prime in prescribed interval')


def main(folder):
    panels=[]; secrets=[]
    for bits in (24,32,40,48):
        p,q=select(bits,'p'),select(bits,'q')
        N=p['prime']*q['prime']
        assert N.bit_length()==bits
        panels.append(N)
        secrets.append({'N':N,'bits':bits,'p':p,'q':q})
    (folder/'moduli.json').write_text(json.dumps(panels,indent=2)+'\n')
    (folder/'fixture_verification_key.json').write_text(json.dumps(secrets,indent=2)+'\n')
if __name__=='__main__':
    main(Path(sys.argv[1]))
