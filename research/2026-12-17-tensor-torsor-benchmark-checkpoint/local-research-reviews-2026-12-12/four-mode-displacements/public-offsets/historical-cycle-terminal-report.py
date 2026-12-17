"""Read three sealed files and print JSON. Usage: python3 historical-cycle-terminal-report.py BLOCK_DIR

CM clock totals retain the original 'cm' mapping. The parallel 'cm_by_model' tables
use 'sufficient_intakes' for an eligible return that passed the ordinary order audit.
The per-model 'ordinary_guard_hits' count is the same ordinary_* disposition as 'ordinary_hits'.
"""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import sqlite3
import zlib


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    digest=hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda:source.read(1024*1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def number(value, label, integer=False):
    valid=type(value) is int if integer else type(value) in (float,int)
    check(valid and math.isfinite(value) and value>=0, "invalid "+label)
    return value


def cm_model(row):
    raw_model=row["raw"].get("model")
    canonical={"-1":"j=1728","1728":"j=1728","j1728":"j=1728","j=1728":"j=1728","-2":"-2","-7":"-7"}
    reported=canonical.get(str(row.get("cm_model",raw_model if raw_model is not None else "j=1728")))
    check(reported is not None,"unknown CM model")
    if raw_model is not None:
        check(reported==canonical.get(str(raw_model)),"CM wrapper and payload models disagree")
    return reported


def cm_counts(row, hits, model=None):
    if model is None:
        model=cm_model(row)
    raw=row["raw"]
    check(raw["b1"]==row["bound"],"CM bound mismatch")
    check(bool(hits)==(raw["status"]=="split"),"CM split status mismatch")
    stats=Counter(trials=1, global_chunk_returns=number(raw["global_chunk_returns"],"chunk returns",True),
                  chunks_checked=number(raw["chunks_checked"],"chunks",True))
    event=raw.get("prime_return")
    if event is not None:
        check(isinstance(event.get("eligible"),bool),"missing CM eligibility")
        stats["prime_returns"]+=1
        stats["eligible_intakes" if event["eligible"] else "ineligible_intakes"]+=1
    equal_orders=raw.get("ordinary_order_audit")=="equal_native_orders"
    sufficient=event is not None and event["eligible"] and equal_orders
    if sufficient:
        stats["sufficient_intakes"]+=1
    if equal_orders:
        stats["equal_native_orders"]+=1
    if raw.get("status")=="singular_origins":
        stats["singular_origins"]+=1
    if raw.get("status")=="certificate_exception":
        check(sufficient and not hits,"certificate exception lacks its audited intake")
        stats["certificate_exceptions"]+=1
    if hits:
        check(len(hits)==1 and int(raw["factor"])==int(hits[0][1]) and raw["split_kind"]==hits[0][0],
              "CM hit disagreement")
        kind=raw["split_kind"]
        if kind=="cm_eigenvalue":
            check(model=="j=1728" and sufficient,"legacy eigenvalue hit lacks its audited intake")
            stats["cm_eigenvalue_hits"]+=1
        elif kind=="cm_isogeny_eigenvalue":
            check(model in ("-2","-7") and sufficient,"isogeny eigenvalue hit lacks its audited intake")
            stats["cm_isogeny_eigenvalue_hits"]+=1
        elif kind in ("cm_scalar/x","cm_scalar/y","cm_scalar/z"):
            check(model in ("-2","-7") and sufficient,"isogeny scalar guard lacks its audited intake")
            stats["cm_scalar_coordinate_guards"]+=1
        elif kind.startswith("ordinary_"):
            stats["ordinary_hits"]+=1
        else:
            stats["other_cm_worker_hits"]+=1
    return stats



def comparison_groups(row):
    groups=row["comparison_groups"]
    check(isinstance(groups,list) and bool(groups),"missing comparison groups")
    ordered=[]
    for group in groups:
        names=group["columns"]
        check(isinstance(names,list) and names and all(isinstance(k,str) and k in row["tests"] for k in names),
              "invalid comparison group columns")
        ordered.extend(names)
        cost=number(group["cpu_s"],"comparison group CPU")
        number(group["wall_s"],"comparison group wall time")
        path=group["path"]
        if len(names)==1:
            check(path=="original_single_column","invalid single-column comparison path")
            measured=number(row["tests"][names[0]][3],"single-column CPU")
            check(measured==round(cost,6),"single-column timing differs from its group")
        else:
            check(path in ("combined_unit","original_after_nonunit","original_without_registration"),
                  "invalid joint comparison path")
            check(all(row["tests"][name][3] is None for name in names),"unexpected individual time for a joint comparison")
    check(ordered==list(row["tests"]),"comparison groups do not partition sections in order")
    return groups

def account(row, method, n, bucket):
    hits=row["hits"]
    for _,raw_factor in hits:
        factor=int(raw_factor)
        check(1<factor<n and n%factor==0,"reported proper gcd fails exact division")
    stats=bucket["totals"]
    stats["completed"]+=1
    stats["rows_with_proper_gcd"]+=bool(hits)
    stats["reported_proper_gcds"]+=len(hits)
    stats["worker_wall_s"]+=number(row["wall_s"],"worker wall time")
    if method=="cm":
        model=cm_model(row)
        counters=cm_counts(row,hits,model)
        bucket.setdefault("cm",Counter()).update(counters)
        model_tables=bucket.setdefault("cm_by_model",{})
        if model not in model_tables:
            metrics=("sufficient_intakes","ordinary_guard_hits","certificate_exceptions",
                     "cm_isogeny_eigenvalue_hits","cm_eigenvalue_hits","cm_scalar_coordinate_guards")
            model_tables[model]=Counter(dict.fromkeys(metrics,0))
        model_tables[model].update(counters)
        model_tables[model]["ordinary_guard_hits"]+=counters["ordinary_hits"]
        return
    if method=="ecm":
        check(row["bound"]==row["bounds"][0],"ECM bound mismatch")
        bucket.setdefault("stage2_bound_rows",Counter())[str(number(row["bounds"][1],"ECM second bound",True))]+=1
        stats["whole_modulus_returns"]+=number(row["global_returns"],"ECM whole returns",True)
        return
    stats["geometry_cpu_s"]+=number(row["geometry_cpu_s"],"geometry CPU")
    clock=row.get("cpu_clock")
    backend="original" if clock is None else clock["backend"]
    check(backend in ("original","gmp"),"unknown tensor arithmetic backend")
    breakdown=bucket.setdefault("by_tensor_backend",{}).setdefault(backend,{"totals":Counter(),"sections":{}})
    timing=breakdown["totals"]
    timing.update(completed=1,worker_wall_s=row["wall_s"],geometry_cpu_s=row["geometry_cpu_s"])
    if "whole_cpu_s" in row:
        timing.update(whole_cpu_reported_rows=1,whole_cpu_s=number(row["whole_cpu_s"],"whole worker CPU"))
    groups=comparison_groups(row) if "comparison_groups" in row else None
    if groups is not None:
        group_tables=breakdown.setdefault("comparison_groups",{})
        for group in groups:
            label=" + ".join(group["columns"])
            entry=group_tables.setdefault(label,{"columns":group["columns"],"paths":{}})
            path_totals=entry["paths"].setdefault(group["path"],Counter())
            path_totals.update(batches=1,cpu_s=group["cpu_s"],wall_s=group["wall_s"])
            timing.update(comparison_cpu_s=group["cpu_s"],comparison_wall_s=group["wall_s"])
    sections=bucket.setdefault("sections",{})
    section_hits=Counter(tag for tag,_ in hits)
    reported={(tag,int(factor)) for tag,factor in hits}
    for name,(cells,unique,whole,cpu,witness) in row["tests"].items():
        check(re.fullmatch(r"[A-Za-z][A-Za-z0-9_/-]{0,79}",name),"invalid section label")
        valid=number(cells,"nominal pairs",True)>=number(unique,"distinct-value pairs",True)
        check(valid and number(whole,"whole pairs",True)<=cells,"inconsistent section pair counts")
        check(section_hits.pop(name,0)==int(witness is not None),"tensor section hit disagreement")
        if witness is not None:
            check((name,int(witness[0])) in reported,"tensor witness differs from reported proper gcd")
        measures=dict(batches=1,nominal_pairs=cells,
            distinct_value_pairs=unique,whole_modulus_pairs=whole,proper_witness_rows=int(witness is not None))
        if groups is None or cpu is not None:
            measures["cpu_s"]=number(cpu,"section CPU")
        else:
            measures["jointly_timed_batches"]=1
        sections.setdefault(name,Counter()).update(measures)
        breakdown["sections"].setdefault(name,Counter()).update(measures)
        if groups is None:
            timing["comparison_cpu_s"]+=cpu
    for name,count in section_hits.items():
        check(name in ("guard","setup"),"unidentified extra tensor hit")
        stats[name+"_proper_gcds"]+=count


def report(folder):
    folder=Path(folder)
    files={k:folder/k for k in ("trials.sqlite3","freeze.json","summary.json")}
    summary=json.loads(files["summary.json"].read_bytes())
    freeze=json.loads(files["freeze.json"].read_bytes())
    check(summary["state"] in ("deadline","verified_split"),"block is not terminal")
    check(summary["block"]==freeze["block"] and all(v==0 for v in summary["active"].values()),"active or different block")
    methods=set(freeze["policy"]["workers"])
    check(methods and methods.issubset({"tensor","ecm","cm"}),"unknown worker kind")
    meta={r["name"]:r for r in freeze["inputs"]}
    check(len(meta)==len(freeze["inputs"]),"duplicate input label")
    for r in meta.values():
        check(hashlib.sha256(r["n"].encode("ascii")).hexdigest()==r["sha256"],"input digest mismatch")
    expected=Counter({tuple(t[:3]):t[3] for t in summary["counts"]})
    check(len(expected)==len(summary["counts"]),"duplicate summary count")
    seen=Counter()
    inputs={name:{"cohort":r.get("panel"),"decimal_sha256":r["sha256"],"states":{},"settings":{}} for name,r in meta.items()}
    # immutable=1 prevents SQLite from opening or creating any WAL or SHM file.
    with sqlite3.connect(files["trials.sqlite3"].resolve().as_uri()+"?mode=ro&immutable=1",uri=True) as db:
        check(db.execute("PRAGMA integrity_check").fetchall()==[("ok",)],"sealed ledger failed integrity check")
        for kind,name,state,blob in db.execute("SELECT kind,label,state,payload FROM trials"):
            check(kind in methods and name in inputs and state in ("clear","hit","interrupted","error"),"unsealed or unknown trial")
            seen[kind,name,state]+=1
            dest=inputs[name]
            dest["states"].setdefault(kind,Counter())[state]+=1
            if state in ("interrupted","error"):
                continue
            row=json.loads(zlib.decompress(blob))
            bound=number(row["bound"],"bound",True)
            check(bool(row["hits"])==(state=="hit"),"row state conflicts with its payload")
            bucket=dest["settings"].setdefault(f"{kind}/{bound}",{"totals":Counter()})
            account(row,kind,int(meta[name]["n"]),bucket)
    check(dict(seen)==dict(expected),"summary counts differ from the standalone SQLite snapshot")
    winners=sum(any(states.get("hit",0)>0 for states in r["states"].values()) for r in inputs.values())
    check(bool(winners)==(summary["state"]=="verified_split"),"terminal state conflicts with ledger hits")
    return dict(schema=1,block=freeze["block"],state=summary["state"],start_utc=summary["start"],
        deadline_utc=summary["deadline"],terminal_utc=summary["utc"],inputs=inputs,
        distinct_inputs_with_proper_gcd=winners,source_sha256={k:sha(p) for k,p in files.items()},
        sqlite_integrity="ok",summary_counts_verified=True,
        witness_verification="Exact division of ledger-reported proper gcds; independent winner replay is outside this three-file report.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    print(json.dumps(report(parser.parse_args().folder),indent=2,sort_keys=True))
