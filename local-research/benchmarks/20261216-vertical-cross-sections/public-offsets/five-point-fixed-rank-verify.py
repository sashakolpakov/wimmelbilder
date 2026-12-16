"""Post-seal group-law verification of every printed signed-section collision."""
from collections import Counter
from hashlib import sha256
import importlib.util
import json
from math import lcm
from pathlib import Path
from time import perf_counter

HERE=Path(__file__).resolve().parent


def load(name,file):
    spec=importlib.util.spec_from_file_location(name,HERE/file)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def main():
    grade=load("grade","five-point-section-grade.py")
    fixed=load("fixed","five-point-fixed-rank-panel.py")
    inputs=HERE/"five-point-fixed-rank-rows.jsonl"
    rows=[json.loads(t) for t in inputs.read_text().splitlines()]
    fresh=HERE/"five-point-fixed-rank-fresh-rows.jsonl"
    new=[json.loads(t) for t in fresh.read_text().splitlines()]
    assert len(rows)==120 and len(new)==24
    freeze=HERE/"five-point-fixed-rank-fresh-freeze.json"
    fr=json.loads(freeze.read_text())
    assert sha256((HERE/"five-point-fixed-rank-fresh.py").read_bytes()).hexdigest()==fr["source_sha256"]
    assert fr["rows"]==[{k:r[k] for k in ("label","prime_bits","n")} for r in new]
    native=[]
    for use_fixed in (True,False):
        grade.FIVE.curve=fixed.fixed_curve if use_fixed else fixed.five.curve
        test=(rows if use_fixed else [])+[
            dict(family="unseen", label=r["label"],n=r["n"],**r["fixed" if use_fixed else "interpolated"]) for r in new]
        for row in test:
            if not row["stage"].startswith("arity"):
                continue
            n=int(row["n"])
            v=grade.pari_check(row,5,lcm(*range(1,1022))*(n*n-1))
            v.update(family=row["family"],policy="fixed" if use_fixed else "interpolated")
            native.append(v)
    counts=Counter()
    stages={"fixed":Counter(),"interpolated":Counter()}
    for row in new:
        f,i = [bool(row[k]["factor"]) for k in ("fixed","interpolated")]
        counts["shared" if f and i else "fixed_only" if f else "interpolated_only" if i else "neither"]+=1
        for k in stages:
            stages[k][row[k]["stage"]]+=1
            val=row[k]["factor"]
            if val:assert 1<val<int(row["n"]) and int(row["n"])%val==0
    cpu={k:sum(sum(r[k]["cpu"].values()) for r in new) for k in stages}
    output=dict(input_sha256=sha256(inputs.read_bytes()).hexdigest(),fresh_sha256=sha256(fresh.read_bytes()).hexdigest(),
                fresh_freeze_sha256=sha256(freeze.read_bytes()).hexdigest(),fresh_cohort_overlap=counts,
                fresh_first_stages=stages,fresh_cpu=cpu,pari_signed_sections=native)
    (HERE/"five-point-fixed-rank-verify.json").write_text(json.dumps(output,indent=2)+"\n")
    print(len(native),counts)


if __name__=="__main__":
    main()
