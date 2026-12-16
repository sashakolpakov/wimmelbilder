"""Run and grade two public affine-exponent schedules on the same Lucas trace."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import time

from flint import fmpz


HERE = Path(__file__).resolve().parent
MANIFEST = HERE.parent / "user-rsa-28-decimals.tsv"
HEIGHTS = (2, 4, 8, 16, 32)


def odd_part(k):
    return k // (k & -k)


def seeded_integer(label, lo, hi):
    bits = (hi - lo).bit_length()
    raw = hashlib.shake_256(label.encode("ascii")).digest((bits+63)//8+1)
    return lo + int.from_bytes(raw, "big") % (hi-lo+1)


def prime_at_or_after(k):
    k |= 1
    while not fmpz(k).is_prime():
        k += 2
    return k


def choose_trace(n):
    for t in range(3, 1027):
        hits = [g for a in (t-2, t+2) if 1 < (g := math.gcd(a,n)) < n]
        if hits:
            return t, hits
        if fmpz(t*t-4).jacobi(n) == -1 and fmpz(t+2).jacobi(n) == -1:
            return t, []
    return None, []


def control_inputs():
    rows = []
    for j in range(16):
        p, q = [prime_at_or_after(seeded_integer(f"affine-control-v1/{j}/{i}", 1<<37, (1<<38)-10000)) for i in (0,1)]
        assert p != q
        rows.append((f"ordinary-{j}",p,q))
    for character in (1,-1):
        ell = prime_at_or_after((1<<27)+character*913)
        while not fmpz(p := (1<<32)*ell+character).is_prime():
            ell = prime_at_or_after(ell+2)
        residue = -7*pow(19,-1,ell) % ell
        q = (p//ell)*ell + residue
        while True:
            q += ell
            if q != p and fmpz(q).is_prime():
                t, setup = choose_trace(p*q)
                if t is not None and not setup and fmpz(t*t-4).jacobi(p) == character:
                    break
        rows.append((f"designed-{character}",p,q))
    return rows


def lucas_worker(n,t,e):
    answer = subprocess.run([sys.argv[2]],input=f"{n:x} {t:x} {e:x}\n",
                            text=True,capture_output=True,check=True)
    v,_,cost = answer.stdout.split()
    return int(v,16),float(cost)


def doubling(n,t):
    factors = set()
    saturated = False
    for i in range(n.bit_length()+2):
        for endpoint in (2,-2):
            g = math.gcd(t-endpoint,n)
            if 1 < g < n:
                assert n % g == 0
                factors.add(g)
            if g == n:
                saturated = True
        if saturated:
            break
        t = (t*t-2) % n
    return sorted(factors),saturated,i+1


def stage(n,previous,factors):
    cpu = 0.0
    calls = 0
    def apply(entries, value):
        nonlocal cpu,calls
        exponent = math.prod(entries)
        value,used = lucas_worker(n,value,exponent)
        cpu += used
        calls += 1
        return value
    v = apply(factors,previous)
    hits,saturated,probes = doubling(n,v)
    if saturated and not doubling(n,previous)[1] and len(factors)>1:
        lower,upper = 0,len(factors)
        last_clear = previous
        while upper-lower>1:
            mid=(lower+upper)//2
            trial = apply(factors[lower:mid],last_clear)
            more,full,nprobes=doubling(n,trial)
            hits=sorted(set(hits+more))
            probes+=nprobes
            if full:
                upper=mid
            else:
                lower=mid
                last_clear=trial
        final=apply(factors[lower:upper],last_clear)
        more,_,nprobes=doubling(n,final)
        hits=sorted(set(hits+more))
        probes+=nprobes
    return v,dict(factors=hits,full=saturated,probes=probes,terms=len(factors),
                  exponent_bits=math.prod(factors).bit_length(),kernel_cpu=cpu,calls=calls,
                  trace=hashlib.sha256(f"{v:x}".encode()).hexdigest())


def evaluate(label,n,smooth):
    t,found=choose_trace(n)
    out=dict(label=label,n=str(n),trace=t,setup_factors=found,results=[])
    if found or t is None:
        return out
    start,report=stage(n,t,[smooth,odd_part(n-1),odd_part(n+1)])
    out["shared"]=report
    bits=n.bit_length()
    fake=seeded_integer(f"affine-reference-v1/{n}",1<<(bits-1),(1<<bits)-1)|1
    for name,carrier in (("written",n),("matched",fake)):
        level_start=1
        value=start
        for h in HEIGHTS:
            block=[odd_part(a*carrier+sign*b) for a in range(1,h+1)
                   for b in range(1,h+1) if max(a,b)>level_start and math.gcd(a,b)==1
                   for sign in (-1,1)]
            value,report=stage(n,value,block)
            out["results"].append(dict(arm=name,height=h,**report))
            level_start=h
    return out


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("cohort",choices=["hard","controls"])
    parser.add_argument("worker")
    args=parser.parse_args()
    if args.cohort=="hard":
        assert hashlib.sha256(MANIFEST.read_bytes()).hexdigest()=="a06827471b05a414542162855a16d21643173a3cbf3862dff3d6af6869596489"
        inputs=[(i,int(n)) for i,n in (row.split() for row in MANIFEST.read_text().splitlines())]
        assert len(inputs)==28
    else:
        inputs=[(name,p*q) for name,p,q in control_inputs()]
    smooth=odd_part(math.lcm(*range(1,4097)))
    for name,n in inputs:
        start=time.monotonic()
        process=time.process_time()
        row=evaluate(name,n,smooth)
        row.update(wall=time.monotonic()-start,python_cpu=time.process_time()-process)
        print(json.dumps(row,sort_keys=True),flush=True)


if __name__=="__main__":
    main()
