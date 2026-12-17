"""Freeze or execute the interleaved degree-five trace crossing experiment."""

import argparse
import hashlib
import json
from pathlib import Path
from runpy import run_path

from flint import fmpz


HERE=Path(__file__).resolve().parent
NAME="cm-five-million-crossing"
SEED="million-crossings-holdout-2026-12-16-v1"


def hashes():
    names=[f"{NAME}.py",f"{NAME}-panel.py",f"{NAME}-protocol.md","cm-five-vertical-manifest.json"]
    return {name:hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in names}


def fresh_prime(i,slot,bits,exclude):
    for j in range(1000000):
        entropy=hashlib.shake_256(f"{SEED}/{i}/{slot}/{j}".encode()).digest(8)
        value=(int.from_bytes(entropy,"big") & ((1<<bits)-1)) | (1<<(bits-1)) | 1
        if value!=exclude and fmpz(value).is_prime():
            return value
    raise RuntimeError("exhausted deterministic sampling schedule")


def freeze(path):
    old=json.loads((HERE/"cm-five-vertical-manifest.json").read_bytes())["rows"]
    training=[r for r in old if r[:2]==["small","small-36"]]
    core=[r for r in old if r[0] in ("hard","solved","matched","structured")]
    assert len(training)==1 and len(core)==88
    manifest=[["calibration",*training[0][1:]],*core]
    for i in range(12):
        bits=27+i%8
        p=fresh_prime(i,0,bits,None)
        q=fresh_prime(i,1,bits,p)
        manifest.append(["fresh",f"holdout-{i}",str(p*q)])
    assert len({r[2] for r in manifest})==len(manifest)
    data=json.dumps({"width":1024,"centers":[6,8],"sha256":hashes(),"rows":manifest},indent=2)+"\n"
    if path.exists() and path.read_text()!=data:
        raise RuntimeError("existing freeze differs")
    path.write_text(data)


def run(path):
    manifest=json.loads(path.read_text())
    assert manifest["sha256"]==hashes()
    rows=manifest["rows"]
    solver=run_path(str(HERE/f"{NAME}.py"))["search"]
    result=HERE/f"{NAME}-rows.jsonl"
    existing=[json.loads(s) for s in result.read_text().splitlines()] if result.exists() else []
    assert [[r["cohort"],r["label"],r["n"]]for r in existing]==rows[:len(existing)]
    with result.open("a") as out:
        for cohort,label,n in rows[len(existing):]:
            row=solver(int(n),manifest["width"])
            out.write(json.dumps({"cohort":cohort,"label":label,**row},separators=(",",":"))+"\n")
            out.flush()


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("freeze","run"))
    args=parser.parse_args()
    path=HERE/f"{NAME}-manifest.json"
    if args.action=="freeze":
        freeze(path)
    else:
        run(path)
