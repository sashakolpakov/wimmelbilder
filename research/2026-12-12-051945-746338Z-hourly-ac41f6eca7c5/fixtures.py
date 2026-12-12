from hashlib import sha256
import json
import sympy
from pathlib import Path

def draw_prime(bits, index, side, excluded=0):
    base = 3 * 2**(bits//2-2)
    width = 2**(bits//2)-base
    for counter in range(100000):
        msg=f"odd-key-prime-twist-dec12-v1|{bits}|{index}|{side}|{counter}"
        x = base + int.from_bytes(sha256(msg.encode()).digest()) % width
        if x % 2 and x != excluded and sympy.isprime(x):
            return x
    raise RuntimeError("prime search exhausted")

if __name__ == "__main__":
    ns=[]
    for bits in (48,64):
        for i in range(6):
            p=draw_prime(bits,i,0)
            q=draw_prime(bits,i,1,p)
            ns.append(p*q)
            assert ns[-1].bit_length()==bits
    assert len(set(ns))==12
    print(json.dumps(ns,indent=2))
