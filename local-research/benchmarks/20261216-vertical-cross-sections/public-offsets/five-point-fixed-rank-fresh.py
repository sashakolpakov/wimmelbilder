"""Independent second input cohort with two frozen, modulus-only five-point policies."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from hashlib import sha256, shake_256
import json
from pathlib import Path
import subprocess
import sys
from flint import fmpz

HERE=Path(__file__).resolve().parent
SEED="congruent-rank-five-fresh-2026-12-16-independent-1"


def prime(bits,slot,axis,exclude=0):
    for attempt in range(100000):
        key=f"{SEED}|{bits}|{slot}|{axis}|{attempt}".encode()
        z=int.from_bytes(shake_256(key).digest((bits+7)//8),"big") % (1<<bits)
        z|=1|(1<<(bits-1))
        if z!=exclude and fmpz(z).is_prime():return z
    raise ArithmeticError("prime generation exhausted")


def compare(row):
    stages={}
    for code in ("five-point-fixed-rank-panel.py","five-point-n-clock.py"):
        result=json.loads(subprocess.check_output([sys.executable,"-I",str(HERE/code),row["n"]],
                                                  cwd="/tmp",text=True))
        d=result["factor"]
        if d is not None:assert 1<d<int(row["n"]) and int(row["n"])%d==0
        stages["fixed" if "fixed" in code else "interpolated"]=result
    return dict(**row,**stages)


def main():
    rows=[]
    for bits in range(27,42,2):
        for slot in range(3):
            p=prime(bits,slot,0);q=prime(bits,slot,1,p)
            rows.append(dict(label=f"unseen-{bits}-{slot}",prime_bits=bits,n=str(p*q)))
    freeze=dict(utc=datetime.now(timezone.utc).isoformat(),seed=SEED,
                eligibility="first distinct primes independently accepted; fixed lengths; no curve or order filters",
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                original_protocol_sha256=sha256((HERE/"five-point-fixed-rank-freeze.json").read_bytes()).hexdigest(),
                rows=rows)
    with (HERE/"five-point-fixed-rank-fresh-freeze.json").open("x") as out:
        json.dump(freeze,out,indent=2);out.write("\n")
    with (HERE/"five-point-fixed-rank-fresh-rows.jsonl").open("x") as out,ThreadPoolExecutor(max_workers=2) as pool:
        for row in pool.map(compare,rows):
            out.write(json.dumps(row)+"\n");out.flush()


if __name__=="__main__":
    main()
