"""CM curve selection and exact, bounded-size Hasse coefficient replay."""
import argparse
from hashlib import shake_256
import json
from math import gcd
from pathlib import Path
from time import process_time
from flint import fmpz, fmpz_mod_poly_ctx

CM = [(-4,1728), (-3,0), (-7,-3375), (-8,8000), (-11,-32768), (-19,-884736),
      (-43,-884736000), (-67,-147197952000), (-163,-262537412640768000)]

def select(n):
    for d, j in CM:
        char = fmpz(d).jacobi(n)
        if char == 0:
            g = gcd(d,n)
            if 1 < g < n:
                return {'setup_factor': g}
        if char != -1:
            continue
        if j == 1728:
            a,b = -1,0
        elif j == 0:
            a,b = 0,1
        else:
            g = gcd(1728-j,n)
            if 1 < g < n:
                return {'setup_factor': g}
            if g == n:
                continue
            k = j * pow(1728-j,-1,n) % n
            a,b = 3*k % n,2*k % n
        g = gcd(-16*(4*a**3+27*b*b),n)
        if 1 < g < n:
            return {'setup_factor': g}
        if g == 1:
            return {'D':d,'j':j, 'a':a,'b':b}
    return {}

def translation(n, i):
    size = (n.bit_length()+7)//8
    bound = 1<<(8*size)
    for retry in range(1000):
        z = int.from_bytes(shake_256(f'cm-control-v1/{n}/{i}/{retry}'.encode()).digest(size),'big')
        if z < bound - bound%n:
            return z%n
    raise RuntimeError('translation rejection limit')

def exact(n,a,b,shifts):
    ring = fmpz_mod_poly_ctx(n)
    x = ring.gen()
    out = []
    for t in shifts:
        y = x+t
        f = y*y*y+a*y+b
        z = int(f.pow_trunc((n-1)//2,n)[n-1])
        out.append({'value':z,'gcd':gcd(z,n)})
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('table', type=Path)
    ap.add_argument('--exact', action='store_true')
    args = ap.parse_args()
    for row in args.table.read_text().splitlines():
        label,raw = row.split()
        n = int(raw)
        start = process_time()
        choice = select(n)
        result = {'id':label,'choice':choice,'cpu_selection':process_time()-start}
        if args.exact:
            if n > 20000:
                raise ValueError('coefficient audit exceeds frozen size cap')
            shifts = [translation(n,i) for i in range(4)]
            result['shifts']=shifts
            models={'fixed_cm':(-1,0), 'fixed_generic':(1,1)}
            if 'D' in choice:
                models['selected'] = choice['a'],choice['b']
            result['tests'] = {k:exact(n,*v,shifts) for k,v in models.items()}
        result['cpu_total'] = process_time()-start
        print(json.dumps(result),flush=True)

if __name__=='__main__':
    main()
