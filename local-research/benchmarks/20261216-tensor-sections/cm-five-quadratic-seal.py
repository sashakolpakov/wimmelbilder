"""Seal and summarize the quadratic coefficient experiments without using any factors."""

from collections import Counter,defaultdict
from datetime import datetime,timezone
from hashlib import sha256
from math import gcd
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
SIZES={"solved":28,"matched":28,"hard":28,"small":48,"sanity":1}


def classify(r,n):
    def proper(x):
        g=int(x)
        assert g>=1 and n%g==0
        return 1<g<n

    flags=set()
    if proper(r["discriminant_norm_gcd"]):
        flags.add("seed_discriminant_split")
    for name in ("Q","Q2","Q5"):
        if name not in r:
            continue
        v=r[name]
        if int(v["invalid_some"])!=1:
            flags.add("invalid_chart")
        if proper(v["invalid_some"]):
            flags.add("projective_chart_split")
        if proper(v["infinity_some"]) or proper(v["infinity_all"]):
            flags.add("preparation_split" if name=="Q" else "doubling_split" if name=="Q2" else "five_torsion_split")
    if "restart_x_gcd" in r and proper(r["restart_x_gcd"]):
        flags.add("restart_split")
    if "scalar_coefficients_gcd" in r:
        flags.add("regular_quadratic")
        if proper(r["scalar_coefficients_gcd"]):
            flags.add("scalar_stability_split")
    if r.get("all_order_5"):
        assert int(r["Q5"]["infinity_all"])==n
        flags.add("order_five_every_component")
        if proper(r["trace_and_scalar_product_gcd"]):
            flags.add("order_five_section_split")
    if "stable_real_sum_gcd" in r:
        assert int(r["scalar_coefficients_gcd"])==n
        flags.add("order_five_both_scalar")
        if proper(r["stable_real_sum_gcd"]):
            flags.add("order_five_both_scalar_section_split")
    stages=("seed_discriminant_split","preparation_split","projective_chart_split","doubling_split","restart_split","five_torsion_split","scalar_stability_split")
    if not any(v in flags for v in stages) and "order_five_section_split" in flags:
        flags.add("section_only_trial")
    if any(x.endswith("_split") for x in flags):
        flags.add("any_split")
    return sorted(flags)


def main():
    freeze=json.loads((HERE/"cm-five-quadratic-freeze.json").read_text())
    files={k:sha256((HERE/k).read_bytes()).hexdigest() for k in freeze["sha256"]}
    assert files==freeze["sha256"]
    raw_panel=(HERE/"cm-line-section-blind.jsonl").read_text().splitlines()
    labs={c:[r["label"] for r in map(json.loads,raw_panel) if r["cohort"]==c] for c in SIZES}
    out={}
    for c,nr in SIZES.items():
        fn=f"cm-five-quadratic-{c}.jsonl"
        raw=(HERE/fn).read_bytes()
        files[fn]=sha256(raw).hexdigest()
        rows=[json.loads(x) for x in raw.splitlines()]
        assert len(rows)==nr and [r["label"] for r in rows]==labs[c]
        v={}
        for d in (5,1):
            trial=Counter()
            labels=defaultdict(set)
            loc=[]
            cpu=0
            for row in rows:
                n=int(row["n"])
                assert row["eligible"]==(n%4==3 and n%5 in (2,3))
                assert len(row["trials"])==4*int(row["eligible"])
                for t in row["trials"]:
                    r=t[f"minus_{d}"]
                    cpu+=r["cpu_seconds"]
                    flags=classify(r,n)
                    for f in flags:
                        trial[f]+=1
                        labels[f].add(row["label"])
                    if "any_split" in flags or "order_five_every_component" in flags:
                        loc.append(dict(label=row["label"],seed=t["seed"],flags=flags))
            key="order_five_section_split"
            earlier=set().union(*(labels[s] for s in ("seed_discriminant_split","preparation_split","projective_chart_split","doubling_split","restart_split","five_torsion_split","scalar_stability_split")))
            v[f"minus_{d}"]=dict(cpu_seconds=cpu,event_trials=trial,event_inputs={s:len(z) for s,z in labels.items()},
                section_exclusive_input_labels=sorted(labels[key]-earlier),records=loc)
        out[c]=dict(total=nr,eligible_inputs=sum(row["eligible"] for row in rows),
                    trials_per_source=sum(len(row["trials"]) for row in rows),streams=v)
    print(json.dumps(dict(sealed_utc=datetime.now(timezone.utc).isoformat(),sha256=files,panel=out),indent=2))


if __name__=="__main__":
    main()

