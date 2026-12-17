"""Bounded post-grade of the pinned first hard-control torsor. Output contains aggregate sizes only."""
import hashlib
import json
import math
import os
from pathlib import Path
import resource
from runpy import run_path
import sqlite3
import subprocess
from time import monotonic
from flint import fmpz

HERE = Path(__file__).resolve().parent
RUNDIR = HERE / "linked-torsor-ten-hour"
TARGET = "8589154bf2116a824dc5a6f52136506a01bd0e582c2328ad24574faa3d9896b9"
DEADLINE = 600


def group_order_above(point, limit, a, c, r, add):
    # Test each possible annihilating integer k=j*w+i, 1<=k<=ceil(sqrt(limit))^2.
    w = math.isqrt(limit)+1
    baby = {}
    v = None
    for i in range(1, w+1):
        v = add(v, point, a, c, r)
        if v is None:
            return i > limit
        baby[v] = i
    step = (v[0], -v[1] % r)
    giant = None
    for j in range(1, w):
        giant = add(giant, step, a, c, r)
        if giant in baby and j*w+baby[giant] <= limit:
            return False
    return True


def prime_range(limit):
    return [i for i in range(2,limit+1)
            if all(i%j for j in range(2, math.isqrt(i)+1))]


def main():
    with sqlite3.connect((RUNDIR/"trials.sqlite3").as_uri()+"?mode=ro", uri=True) as db:
        arm, state, text = db.execute("SELECT arm,state,result FROM trials WHERE task=0").fetchone()
    assert arm==0 and state=="clear" and hashlib.sha256(text.encode()).hexdigest()==TARGET
    row=json.loads(text)
    freeze=json.loads((RUNDIR/"freeze.json").read_text())
    for name,digest in freeze["source_sha256"].items():
        assert hashlib.sha256((RUNDIR/"src"/name).read_bytes()).hexdigest()==digest
    label=freeze["rows"][arm][1];n=int(freeze["rows"][arm][2])
    src=RUNDIR/"src"
    origins=run_path(str(src/"torsor-linked-twist-self-bsgs.py"))["origins"]
    _,chart=origins(n,row["seed"]); A,C,P,lam,Q,_=chart
    assert hashlib.sha256(f"{A}|{C}|{P}|{lam}|{Q}".encode()).hexdigest()==row["curve_id"]
    pp=list(map(int,json.loads((HERE/"six-isogeny-neighbor-generated-keys.json").read_text())[label]))
    assert len(pp)==2 and math.prod(pp)==n
    active=[p for p in pp if fmpz(lam).jacobi(p)==1]; assert len(active)==1;r=active[0]
    ec=run_path(str(src/"torsor-tensor-bilinear-native-grade.py"))
    e=2**16*math.lcm(*range(1,row["B1"]+1,2))
    R=ec["mul"]((P[0]%r,P[1]%r),e,A%r,C%r,r)
    assert R is not None
    limit=554370
    verified=group_order_above(R,limit,A%r,C%r,r,ec["add"])
    result=dict(label=label,task=0,receipt_sha256=TARGET,seed=row["seed"],B1=row["B1"],
                eligible_prime_bits=r.bit_length(),threshold=limit,left_order_above_threshold=verified,
                gp_cpu_limit_seconds=DEADLINE,gp_wall_limit_seconds=DEADLINE)
    def budget():
        os.nice(5)
        resource.setrlimit(resource.RLIMIT_CPU,(DEADLINE, DEADLINE))
    command=(f"default(nbthreads,1);\ndefault(parisizemax,536870912);\n"
             f"print(ellcard(ellinit([0,{A%r},0,{C%r},0],{r})));quit\n")
    start=monotonic()
    try:
        child=subprocess.run(["gp","-fq","-s","192M"],input=command,text=True,
                             capture_output=True,timeout=DEADLINE,preexec_fn=budget)
        if child.returncode==0 and child.stdout.strip().isdigit():
            order=int(child.stdout)
            assert (order-r-1)**2<=4*r
            assert ec["mul"]((P[0]%r,P[1]%r),order,A%r,C%r,r) is None
            result["status"]="completed"
            for bound,count,name in [(255,26462,"frozen"),(1087,32768,"prime_denominator")]:
                rough=order
                for ell in prime_range(bound):
                    while rough%ell==0: rough//=ell
                result[name]=dict(rough_part_bits=rough.bit_length(),
                                  regular_active_hit_cap_log2=round(math.log2(count)+
                                     math.log2(order)-math.log2(order-10)-math.log2(rough),6))
        else:
            result["status"]="cpu_limit" if child.returncode<0 else "gp_error"
            result["exit_code"]=child.returncode
    except subprocess.TimeoutExpired:
        result["status"]="wall_limit"
    result["gp_elapsed_seconds"]=round(monotonic()-start,3)
    print(json.dumps(result,indent=2))

if __name__=="__main__":main()
