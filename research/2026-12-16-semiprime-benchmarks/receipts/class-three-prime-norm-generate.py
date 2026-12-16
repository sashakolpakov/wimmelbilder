"""Generate blinded controls for 4c^e = p u^2 + q v^2, with separate grading witnesses."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from time import monotonic, process_time
import json
import random
import secrets
import sys

from flint import fmpz

HERE = Path(__file__).resolve().parent
PUBLIC = HERE / "class-three-prime-norm-public.json"
KEY = HERE / "class-three-prime-norm-key.json"
# Ordered (label, c, prime e, bit lengths of both u and v). All ratios are in [5/4, 3/2].
SCHEDULE = (
    ("three-norm-01", 30, 131, 64),
    ("three-norm-02", 30, 257, 112),
    ("three-norm-03", 30, 479, 144),
)
SIEVE_BOUND = 65536
BLOCK = 1 << 18

def prime_sieve(n):
    mark = bytearray(b"\x01") * (n+1)
    mark[:2] = b"\x00\x00"
    for p in range(2, isqrt(n)+1):
        if mark[p]:
            mark[p*p::p] = b"\x00" * ((n-p*p)//p+1)
    return [p for p in range(3,n+1) if mark[p]]

def dump(path, value):
    tmp = path.with_name(path.name+".new")
    tmp.write_text(json.dumps(value,indent=2)+"\n")
    tmp.replace(path)

def generate(task, secret):
    started = monotonic(); cpu = process_time()
    label,c,e,bits = task
    assert 2<e<=4096 and all(e%r for r in range(2,isqrt(e)+1))
    seed = int.from_bytes(sha256(bytes.fromhex(secret)+b"\0"+label.encode()).digest())
    rng = random.Random(seed)
    def coefficient():
        return (3 << (bits-2)) | rng.getrandbits(bits-2) | 1
    while True:
        u,v=coefficient(),coefficient()
        if gcd(u,v)==gcd(u*v,c)==1:
            break
    K = 4*c**e
    U,V = u*u,v*v
    # Lower/upper p are floor/ceil rational endpoints of the fixed q/p band.
    lo = (2*K+2*U+3*V-1)//(2*U+3*V)
    hi = 4*K//(4*U+5*V)
    p_res = (K*pow(U,-1,V))%V
    if p_res%2==0:p_res+=V
    step_p = 2*V; step_q = 2*U
    zlo=(lo-p_res+step_p-1)//step_p
    zhi=(hi-p_res)//step_p
    assert zhi-zlo>1<<80
    # Uniform starting progression index in the middle half of the p interval.
    # The radius is macroscopic, so a public small rational balance ratio is not planted.
    quarter=(zhi-zlo)//4
    start=rng.randrange(zlo+quarter,zhi-quarter+1)
    p0=p_res+step_p*start
    q0=(K-p0*U)//V
    assert p0*U+q0*V==K and p0%2==q0%2==1
    forbidden=[]
    for l in prime_sieve(SIEVE_BOUND):
        a=step_p%l;b=step_q%l
        roots=set()
        if a: roots.add((-p0*pow(a,-1,l))%l)
        else: assert p0%l
        if b: roots.add((q0*pow(b,-1,l))%l)
        else: assert q0%l
        for root in sorted(roots):forbidden.append((l,root))
    scanned=0; tests_p=0;tests_q=0
    while start+scanned<=zhi:
        span=min(BLOCK,zhi-start-scanned+1)
        live=bytearray(b"\x01")*span
        for l,root in forbidden:
            onset=(root-scanned)%l
            if onset<span:live[onset::l]=b"\x00"*((span-onset+l-1)//l)
        j=live.find(b"\x01")
        while j>=0:
            t=scanned+j
            p=p0+step_p*t;q=q0-step_q*t
            tests_p+=1
            if fmpz(p).is_probable_prime():
                tests_q+=1
                if fmpz(q).is_probable_prime():
                    n=p*q
                    assert p!=q and gcd(u*v,c*n)==1 and gcd(c,n)==1
                    assert (u&v&1)==1 and p*U+q*V==K and 5*p<=4*q and 2*q<=3*p
                    assert c==30 and n%8==7 and (-n)%3==1 and pow((-n)%5,2,5)==1
                    return dict(label=label,c=c,e=e,n=str(n),p=str(p),q=str(q),u=str(u),v=str(v),
                                coefficient_bits=bits,n_bits=n.bit_length(),p_bits=p.bit_length(),q_bits=q.bit_length(),
                                attempted_progression_positions=t+1,sieve_positions=span+scanned,
                                probable_prime_tests_p=tests_p,probable_prime_tests_q=tests_q,
                                cpu_seconds=round(process_time()-cpu,6),wall_seconds=round(monotonic()-started,6))
            j=live.find(b"\x01",j+1)
        scanned+=span
    raise RuntimeError("initial progression exhausted")

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--workers",type=int,default=3)
    ap.add_argument("--replay",metavar="LABEL",help="recompute one position from the separate private seed")
    args=ap.parse_args()
    if KEY.exists():data=json.loads(KEY.read_text())
    else:
        if PUBLIC.exists():raise SystemExit("Key missing for existing public file")
        secret=secrets.token_hex(32)
        data=dict(seed=secret,seed_sha256=sha256(bytes.fromhex(secret)).hexdigest(),
                  schedule=SCHEDULE,ratio_q_over_p=["5/4","3/2"],sieve_limit=SIEVE_BOUND,sieve_block=BLOCK,rows={})
        dump(HERE/"class-three-prime-norm-commit.json",dict(schedule=SCHEDULE,seed_sha256=data["seed_sha256"],
            source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
            reference_sha256=sha256((HERE/"class-prime-form-structured.py").read_bytes()).hexdigest()))
        dump(KEY,data)
    if args.replay:
        task=next(t for t in SCHEDULE if t[0]==args.replay)
        got=generate(task,data['seed']); saved=data['rows'][task[0]]
        for k in ('n','p','q','u','v','e','c','attempted_progression_positions','probable_prime_tests_p',
                  'probable_prime_tests_q'):
            assert saved[k]==got[k],k
        print(task[0],"validated");return
    todo=[r for r in SCHEDULE if r[0] not in data['rows']]
    dump(PUBLIC,[dict(label=k,n=v['n']) for k,v in sorted(data['rows'].items())])
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        jobs={ex.submit(generate,t,data['seed']):t for t in todo}
        for f in as_completed(jobs):
            row=f.result();data['rows'][row['label']]=row
            dump(KEY,data)
            dump(PUBLIC,[dict(label=k,n=v['n']) for k,v in sorted(data['rows'].items())])
            print(row['label'],row['n_bits'],row['attempted_progression_positions'],row['cpu_seconds'],flush=True)
if __name__=="__main__":main()
