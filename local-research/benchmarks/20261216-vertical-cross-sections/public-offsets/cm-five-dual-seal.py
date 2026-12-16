"""Seal the direct Lucas/ordinary-comparator run, without consulting factor keys."""

from collections import Counter,defaultdict
from datetime import datetime,timezone
from hashlib import sha256
from math import gcd
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent

def main():
    freeze=json.loads((HERE/"cm-five-dual-freeze.json").read_text())
    for rel,known in freeze["sha256"].items():
        assert sha256((HERE.parent/rel).read_bytes()).hexdigest()==known
    src=(HERE/"cm-five-dual-rows.jsonl").read_bytes()
    rows=list(map(json.loads,src.splitlines()))
    manifest=json.loads((HERE/"cm-five-vertical-manifest.json").read_text())["rows"]
    assert len(rows)==len(manifest)==137
    summary=defaultdict(lambda:dict(inputs=0,setup_inputs=0,curve_inputs=0,ordinary_inputs=0,curve_cpu=0.0,ordinary_cpu=0.0,curve_hits=[],ordinary_hits=[]))
    for row,(c,label,ns) in zip(rows,manifest,strict=True):
        assert (c,label,ns)==(row["family"],row["label"],row["n"])
        n=int(ns)
        data=summary[c];data["inputs"]+=1
        proper=lambda g:1<g<n
        cg=int(row["jacobi_negative_torus"]["gcd"])
        assert cg>=1 and n%cg==0
        data["ordinary_inputs"]+=proper(cg)
        if proper(cg):
            data["ordinary_hits"].append(dict(label=label,factor=str(cg)))
        cmp=row["jacobi_negative_torus"]
        data["ordinary_cpu"]+=cmp["selection_cpu"]+cmp["ladder_cpu"]
        setups=False;win=False
        assert [w["c"] for w in row["dual"]]==[1,2,3]
        for w in row["dual"]:
            if proper(int(w["setup_gcd"])):
                setups=True
            for mode in ("smooth","lifted"):
                if mode not in w:continue
                a,b=map(int,w[mode])
                g=gcd(n,((a-2)**2+80*b*b)%n)
                assert g==int(w[mode+"_gcd"]) and n%g==0
                if proper(g):
                    win=True
                    data["curve_hits"].append(dict(label=label,c=w["c"],clock=mode,factor=str(g)))
            data["curve_cpu"]+=w.get("smooth_cpu",0)+w.get("lift_cpu",0)
        data["setup_inputs"]+=setups;data["curve_inputs"]+=win
    print(json.dumps(dict(sealed_utc=datetime.now(timezone.utc).isoformat(),rows_sha256=sha256(src).hexdigest(),
        freeze_sha256=sha256((HERE/"cm-five-dual-freeze.json").read_bytes()).hexdigest(),cohorts=summary),indent=2))

if __name__=="__main__":
    main()

