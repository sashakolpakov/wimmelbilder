"""Grade the fixed rational-subgroup campaign after every n-only row has sealed."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    freeze=HERE/"five-point-fixed-rank-freeze.json"
    manifest=json.loads((HERE/"three-point-section-manifest.json").read_text())["rows"]
    current=HERE/"five-point-fixed-rank-rows.jsonl"
    comparator=HERE/"five-point-n-clock-rows.jsonl"
    a=[json.loads(s) for s in current.read_text().splitlines()]
    b=[json.loads(s) for s in comparator.read_text().splitlines()]
    assert len(a)==len(b)==len(manifest)==120
    frozen=json.loads(freeze.read_text())
    assert all(digest(HERE/name)==value for name,value in frozen["files"].items())
    scores={}
    hits=[]
    for m,x,y in zip(manifest,a,b):
        for row in (x,y):
            assert [row[k] for k in ("family","label","n")]==m
            if row["factor"]:
                d=row["factor"]; n=int(row["n"])
                assert 1<d<n and n%d==0
        f=m[0]
        if f not in scores:
            scores[f]=dict(cases=0,fixed_hits=0,interpolated_hits=0,shared=0,
                           fixed_only=0,interpolated_only=0,neither=0,
                           fixed_cpu=0.,interpolated_cpu=0.,fixed_stages=Counter())
        s=scores[f];s["cases"]+=1
        xf,yf=bool(x["factor"]),bool(y["factor"])
        s["fixed_hits"]+=xf;s["interpolated_hits"]+=yf
        s["shared" if xf and yf else "fixed_only" if xf else "interpolated_only" if yf else "neither"]+=1
        s["fixed_stages"][x["stage"]]+=1
        s["fixed_cpu"]+=sum(x["cpu"].values());s["interpolated_cpu"]+=sum(y["cpu"].values())
        if xf:
            hits.append({k:x.get(k) for k in ("family","label","n","factor","stage","operation","address")}
                        | {"other_factor":int(x["n"])//x["factor"],"interpolated_split":yf})
    output=dict(freeze_sha256=digest(freeze),rows_sha256=digest(current),comparator_sha256=digest(comparator),
                engineering_goal="at least 12/28 actual hard proper divisors",scores=scores,
                verified_fixed_divisions=hits)
    (HERE/"five-point-fixed-rank-grade.json").write_text(json.dumps(output,indent=2)+"\n")
    print([(k,s["fixed_hits"],s["interpolated_hits"],s["fixed_stages"]) for k,s in scores.items()])


if __name__=="__main__":
    main()
