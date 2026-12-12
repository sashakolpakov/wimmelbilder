"""One exact-law seeded draw on each of the first twelve public prime helpers."""
import hashlib
import json
import math
import random
import sys
from sympy import jacobi_symbol, nextprime
from original_pilot import ALLOWED, sample_form, pari_checks, cut


def run(N):
    # Inputs are just the modulus and built-in public constants.
    ell=3
    probes=[]
    records=[]
    while len(records)<12:
        ell=int(nextprime(ell))
        divisor=math.gcd(ell,N)
        symbol=int(jacobi_symbol(ell,N))
        accepted=divisor==1 and symbol==-1 and ell%8 in ALLOWED[N%8]
        probes.append(dict(prime=ell,gcd=divisor,jacobi=symbol,accepted=accepted))
        if not accepted:
            continue
        D=-ell*N
        if D%4!=1:D*=4
        label=(f'odd-key-prime-twist-dec12-v1|haar|prime|{N}' if len(records)==0
               else f'odd-key-spread-twelve-v1|haar|{N}|{ell}')
        seed=int.from_bytes(hashlib.sha256(label.encode('ascii')).digest(),'big')
        form,count=sample_form(D,random.Random(seed))
        (success,key,test,height,last),=pari_checks(D,[form])
        draw=dict(form=form,proposals=count,key=key,identity_test=test,relation=success,
                  terminal=last,e=height,factors=cut(N,last) if success else [])
        records.append(dict(ell=ell,D=D,probe=len(probes),draw=draw))
    return dict(N=N,probes=probes,fields=records)


if __name__=='__main__':
    print(json.dumps(run(int(sys.argv[1])),separators=(',',':')))
