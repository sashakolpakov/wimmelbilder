"""Grade the three clocks on one frozen curve's native groups without reselecting curves."""
from collections import defaultdict
from hashlib import sha256
from math import gcd, lcm, log2, prod
from pathlib import Path
from statistics import median
import json


HERE=Path(__file__).resolve().parent
LEVELS=(255,2047,8191)


def main():
    curve_receipt=(HERE/"five-point-fixed-rank-rows.jsonl").read_bytes()
    group_bytes=(HERE/"five-point-fixed-rank-cm-grade.json").read_bytes()
    groups=json.loads(group_bytes)
    assert sha256(curve_receipt).hexdigest()==groups["sealed_input_only_rows_sha256"]
    manifest=(HERE/"ordinary-critical-cross-slice-freeze.json").read_bytes()
    panel={label:int(n) for _,label,n in json.loads(manifest)["rows"]}
    by_label=defaultdict(list)
    for g in groups["graded_native_groups"]:
        if g["family"]=="matched":
            by_label[g["label"]].append(g)
    assert by_label.keys()==panel.keys() and len(panel)==28
    primes={b:(1<<16)*lcm(*range(1,b+1,2)) for b in LEVELS}
    native=[]
    for label,n in panel.items():
        rows=sorted(by_label[label],key=lambda g:int(g["r"]))
        assert len(rows)==2 and prod(int(g["r"]) for g in rows)==n
        for role,g in zip(("smaller","larger"),rows):
            shape=list(map(int,g["group_invariants"]))
            order=int(g["H"])
            assert prod(shape)==order and shape[1]%shape[0]==0
            assert g["actual_five_point_orders_have_prime_above_2pow20"] == [1]*5
            image={b:prod(s//gcd(s,primes[b]) for s in shape) for b in LEVELS}
            assert image[255]%image[2047]==image[2047]%image[8191]==0
            native.append({"label":label,"role":role,"image":image,"group":order})
    summary={}
    for low,high in ((255,2047),(2047,8191),(255,8191)):
        contraction=[r["image"][low]//r["image"][high] for r in native]
        winner=native[max(range(len(native)),key=contraction.__getitem__)]
        select=lambda row:{
            "label":row["label"],"role":row["role"],
            "exact_image_contraction":row["image"][low]//row["image"][high],
            "low_image_log2":round(log2(row["image"][low]),4),
            "high_image_log2":round(log2(row["image"][high]),4),
            "high_single_cell_negative_log2_cap":
                round(log2(row["image"][high]/4)+log2((row["group"]-10)/row["group"]),4)}
        summary[f"{low}_to_{high}"]={
            "roles_with_contraction_over_100":sum(v>100 for v in contraction),
            "inputs_with_a_role_over_100":len({r["label"] for r,c in zip(native,contraction) if c>100}),
            "inputs_with_both_roles_over_100":sum(all(v>100 for v in contraction[i:i+2]) for i in range(0,len(native),2)),
            "median_contraction":median(contraction), "largest_contraction_after_grading":select(winner),
            "first_input_predeclared":[select(r) for r in native if r["label"]=="matched-hard-0"]}
    out={"control_manifest_sha256":sha256(manifest).hexdigest(),
         "original_modulus_only_receipt_sha256":sha256(curve_receipt).hexdigest(),
         "prior_group_table_sha256":sha256(group_bytes).hexdigest(),"inputs":28,"native_roles":len(native),
         "fixed_curve":"y^2=x^3-531670544130^2*x","report":"exact ratio and logarithms only",
         "all_actual_points_survive_all_clocks":True,
         "high_clock_image_log2_min_median_max":[round(f,4) for f in
            [min(log2(r["image"][8191]) for r in native),
             median(log2(r["image"][8191]) for r in native),max(log2(r["image"][8191]) for r in native)]],
         "cross_clock":summary}
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
