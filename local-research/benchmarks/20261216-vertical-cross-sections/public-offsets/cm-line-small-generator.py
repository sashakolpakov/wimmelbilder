"""Generate the public small input file separately from the solver."""
from hashlib import shake_256
from pathlib import Path
from math import isqrt
import json
HERE=Path(__file__).resolve().parent
def prime(bits,j,side):
    for k in range(10000):
        s=f"cm-line-holdout-v1/{bits}/{j}/{side}/{k}".encode()
        value=(int.from_bytes(shake_256(s).digest(4),"big") & ((1<<(bits-1))-1)) | (1<<(bits-1)) | 1
        if all(value%d for d in range(3,isqrt(value)+1,2)):
            return value
    raise ValueError("prime search exhausted")
def main():
    ns=[]
    for b in (11,15,19,23):
        for j in range(12):
            p,q=prime(b,j,0),prime(b,j,1)
            assert p!=q
            ns.append(str(p*q))
    (HERE/"cm-line-small-moduli.json").write_text(json.dumps(ns,indent=2)+"\n")
if __name__=="__main__":
    main()

