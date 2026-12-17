"""Four rational curves with a written binary multiplier, paired with exponent-one controls."""
import json
import runpy
import sys
from hashlib import shake_256
from math import gcd
from pathlib import Path
from time import process_time
from sympy import isprime

here=Path(__file__).resolve().parent
rational=runpy.run_path(str(here/'elliptic-four-curve-balanced-structured.py'))
ORIGIN=rational['ORIGIN']
SPACING=rational['SPACING']


def multiplier(n):
    return (1<<(2*(n.bit_length()//8)))+1


def generate():
    with (here/'elliptic-four-balanced-power-planted.tsv').open('x') as panel,(here/'elliptic-four-balanced-power-planted-key.tsv').open('x') as key:
        for bits in (233,521,1023):
            tick=process_time()
            for tries in range(1,10000000):
                word=shake_256(f'four-curve-balanced-wide-power-v1|{bits}|{tries}'.encode()).digest(bits//8+16)
                goal=(1<<(bits-1))+int.from_bytes(word,'big')%(1<<(bits-3))
                p=ORIGIN+(goal-ORIGIN)//SPACING*SPACING
                if not isprime(p):continue
                H=(p-1)//2
                found=None
                for bbits in range(2*bits-2,2*bits+1):
                    B=(1<<(2*(bbits//8)))+1
                    if gcd(H,B)!=1:continue
                    a=(5*pow(B,-1,H))%H
                    for k in (1,2,3):
                        q=a+k*H
                        if 6*p<=5*q<=9*p and q%2 and (p*q).bit_length()==bbits and isprime(q):
                            found=q;break
                    if found:break
                if found:
                    q=found;n=p*q
                    assert B==multiplier(n) and B*q%H==5
                    print(f'w{bits}',n,sep='\t',file=panel,flush=True)
                    print(f'w{bits}',p,q,B,tries,round(process_time()-tick,6),sep='\t',file=key,flush=True)
                    break
            else:
                raise RuntimeError('generation cap')


def run(panel,target):
    with target.open('x') as f:
        for line in panel.read_text().splitlines():
            label,raw=line.split();n=int(raw);B=multiplier(n)
            data=[]
            for b in (1,B):
                out=rational['solve_one'](label,n,b)
                out['B']=str(b);data.append(out)
            print(json.dumps(dict(id=label,n=raw,runs=data),separators=(',',':')),file=f,flush=True)


if __name__=='__main__':
    if sys.argv[1]=='generate':generate()
    else:run(Path(sys.argv[1]),Path(sys.argv[2]))
