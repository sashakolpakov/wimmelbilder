"""Deep signed-order wheel on a primary RSA modulus, with a product-gcd certificate.

Run with row index 0 or 27 and redirect JSON Lines to a file. Giant batches
share one baby polynomial; the upper bound is reported only after clearance.
"""

from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path
import json
import sys
from time import monotonic, process_time

from flint import fmpz_mod_poly_ctx


HERE=Path(__file__).resolve().parent
BABIES=32768
GIANTS=262144
B1=16384
WHEEL=30
STEP=2*WHEEL*(BABIES//8)


def lcm_prefix(m):
    sieve=bytearray([1])*(m+1)
    for j in range(2,isqrt(m)+1):
        if sieve[j]:
            sieve[j*j::j]=bytes((m-j*j)//j+1)
    e=1
    for j in range(2,m+1):
        if not sieve[j]:
            continue
        power=j
        while power<=m//j:
            power*=j
        e*=power
    return e


def emit(**record):
    print(json.dumps(record),flush=True)


def run(index):
    path=HERE/"user-rsa-28-decimals.tsv"
    assert sha256(path.read_bytes()).hexdigest()=="a06827471b05a414542162855a16d21643173a3cbf3862dff3d6af6869596489"
    idx, value=path.read_text().splitlines()[index].split()
    assert int(idx)==index
    n=int(value)
    clock, cpu=monotonic(),process_time()
    exponent=(n-1)*lcm_prefix(B1)*30**n.bit_length()
    x=pow(3,exponent,n)
    emit(index=index,n_sha256=sha256(value.encode()).hexdigest(),B1=B1,babies=BABIES,giants=GIANTS,
         signed_stride=STEP,exponent_bits=exponent.bit_length())
    for setup in (3,x-1):
        divisor=gcd(setup,n)
        if divisor>1:
            emit(index=index,setup_gcd=str(divisor),proper=divisor<n)
            return
    tools=run_path(str(HERE/"folded-wheel-order-benchmark.py"))
    lucas,prog=tools["lucas"],tools["progression"]
    t=(x+pow(x,-1,n))%n
    wt=lucas(t,WHEEL,n)
    roots=[]
    for r in range(1,WHEEL):
        if gcd(r,WHEEL)==1:
            roots.extend(prog(lucas(t,WHEEL-r,n),lucas(t,r,n),wt,BABIES//8,n))
    ring=fmpz_mod_poly_ctx(n)
    X=ring.gen()
    level=[X-r for r in roots]
    while len(level)>1:
        level=[level[i]*level[i+1] for i in range(0,len(level),2)]
    poly=level[0]
    giant_trace=lucas(t,STEP,n)
    previous,current=giant_trace,2
    total=1
    all_unit=True
    for offset in range(0,GIANTS,BABIES):
        centers=[]
        for _ in range(BABIES):
            centers.append(current)
            previous,current=current,(current*giant_trace-previous)%n
        values=poly.multipoint_evaluate(centers)
        part=1
        for v in values:
            part=part*int(v)%n
        common=gcd(part,n)
        total=total*part%n
        emit(index=index,batch=offset//BABIES+1,giants_done=offset+BABIES,product_gcd=str(common),
             cpu_s=round(process_time()-cpu,3),wall_s=round(monotonic()-clock,3))
        if common!=1:
            all_unit=False
            for j,val in enumerate(values):
                if gcd(int(val),n)>1:
                    for root in roots:
                        p=gcd(centers[j]-root,n)
                        if 1<p<n:
                            assert n%p==0
                            emit(index=index,divisor=str(p),cofactor=str(n//p),verified=True)
                            return
    emit(index=index,complete=True,all_unit=all_unit,order_gt=STEP*GIANTS-STEP//2 if all_unit else None,
         product_hex=hex(total),product_gcd=str(gcd(total,n)),cpu_s=round(process_time()-cpu,3),
         wall_s=round(monotonic()-clock,3))


if __name__=="__main__":
    if sys.argv[1:] not in (["0"],["27"]):
        raise SystemExit("choose predeclared index 0 or 27")
    run(int(sys.argv[1]))
