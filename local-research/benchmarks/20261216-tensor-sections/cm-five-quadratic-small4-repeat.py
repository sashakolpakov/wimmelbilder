"""Input-only confirmation on one held small modulus with 512 distinct fresh paired seeds."""

from collections import Counter
from hashlib import sha256,shake_256
from math import lcm
from pathlib import Path
from runpy import run_path
from time import process_time
import json

from flint import fmpz

HERE=Path(__file__).resolve().parent
N=3269183
NUM=512
RAW=run_path(str(HERE/"cm-five-quadratic-section.py"))


def draw(j,tag):
    return tuple(int.from_bytes(shake_256(f"{tag}/{N}/{j}/{s}".encode()).digest((N.bit_length()+31)//8),"big")%N for s in (0,1))


def main():
    pred=(HERE/"cm-five-quadratic-small4-rates.json").read_bytes()
    pred_hash=sha256(pred).hexdigest()
    freeze=json.loads((HERE/"cm-five-quadratic-small4-repeat-freeze.json").read_text())
    assert freeze["predicted_rates_sha256"]==pred_hash
    assert freeze["repeat_source_sha256"]==sha256(Path(__file__).read_bytes()).hexdigest()
    assert freeze["base_solver_sha256"]==sha256((HERE/"cm-five-quadratic-section.py").read_bytes()).hexdigest()
    # The calculation below never uses the factor-based predictions as solver input.
    E=(N**4-1)*lcm(*range(1,257))
    while E%5==0:
        E//=5
    seen={draw(j,"cm-five-quadratic-section/v1") for j in range(4)}
    counters={d:Counter() for d in (5,1)}
    costs={d:0.0 for d in counters}
    pair=Counter()
    rows=[]
    j=0
    while len(rows)<NUM:
        x=draw(j,"cm-five-quadratic-small4-repeat/v1")
        j+=1
        if x in seen:
            continue
        seen.add(x)
        rec={"candidate_index":j-1,"coefficients":x}
        for d in (5,1):
            start=process_time()
            r=RAW["probe"](RAW["Quadratic"](N,d),tuple(map(fmpz,x)),E)
            costs[d]+=process_time()-start
            full=bool(r.get("all_order_5",False))
            section=int(r.get("trace_and_scalar_product_gcd",1))
            stable="stable_real_sum_gcd" in r
            assert not full or (1<section<N and N%section==0)
            assert not stable or int(r["stable_real_sum_gcd"])==section
            rec[f"minus_{d}"]={"order_five":full,"stable_both":stable,"section_factor":str(section) if full else None}
            counters[d]["all_order_five"]+=full
            counters[d]["proper_order_five_section"]+=1<section<N
            counters[d]["both_prime_stable"]+=stable
        bits="".join(str(int(rec[f"minus_{d}"]["order_five"])) for d in (5,1))
        pair[bits]+=1
        rows.append(rec)
    print(json.dumps(dict(n=N,number_of_input_only_trials_per_algebra=NUM,predicted_rates_sha256=pred_hash,
        source="disjoint SHAKE domain, reject duplicate coordinate pairs and each of the four discovery pairs",
        outcome_counts={f"minus_{d}":dict(v) for d,v in counters.items()},cpu_seconds=costs,
        paired_full_order_counts_minus5_then_minus1=pair,rows=rows),indent=2))


if __name__=="__main__":
    main()

