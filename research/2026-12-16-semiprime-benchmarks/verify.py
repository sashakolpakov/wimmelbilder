"""Check the published panel identities, outputs and source hashes using Python 3."""
import csv
import hashlib
import json
from math import gcd
from pathlib import Path

root = Path(__file__).resolve().parent
receipts = root / "receipts"
def load(name):
    return json.loads((receipts / name).read_text())
def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))
def lines(name):
    return list(map(json.loads,(receipts/name).read_text().splitlines()))
def split(n,d):
    assert 1 < d < n and n % d == 0

tsv = receipts / "user-rsa-28-decimals.tsv"
assert hashlib.sha256(tsv.read_bytes()).hexdigest() == "a06827471b05a414542162855a16d21643173a3cbf3862dff3d6af6869596489"
hard = {int(i): int(n) for i,n in (line.split("\t") for line in tsv.read_text().splitlines())}
names = table(receipts / "user-rsa-decimal-audit.tsv")
source_root = root / "elliptic" / "source-data"
for f,h in json.loads((root/"elliptic"/"receipt-sha256.json").read_text()).items():
    assert hashlib.sha256((source_root/f).read_bytes()).hexdigest() == h
key = json.loads((source_root/"local-research-reviews-2026-12-12/cubic-reproducibility-audit/known-rsa/grading-key.json").read_text())
solved = {int(r["p"])*int(r["q"]):r["challenge"] for r in key}
data = table(root/"input-results.tsv")
assert len(data)==75 and len({int(row["n"]) for row in data})==75
cohorts = {"hard":(28,0,0), "solved":(28,0,0), "fresh":(16,3,2), "structured":(3,3,3)}
for cohort, (count,ternary_expected,box_expected) in cohorts.items():
    tag="three" if cohort=="structured" else cohort
    records=[row for row in data if row["cohort"]==cohort]
    originals={r["label"]:r for r in load("class-prime-form-ternary-"+tag+".json")["rows"]}
    boxes=load("class-three-prime-norm-box.json" if cohort=="structured" else "class-prime-form-box-"+cohort+".json")
    boxes={r["label"]:r for r in boxes["rows"]}
    assert len(originals)==len(boxes)==len(records)==count
    if cohort in {"fresh","structured"}:
        x=load("class-prime-form-ternary-"+tag+"-extracted.json")["results"]
        extracted={r["label"]:r for r in x}
    else:extracted={}
    for r in records:
        n=int(r["n"]); label=r["label"]; h=originals[label]; box=boxes[label]
        assert n==int(h["n"])==int(box["n"]) and n.bit_length()==int(r["bits"])
        assert int(r["ternary_nonzero_words"])==3**18-1 and int(r["box_nonzero_vectors"])==65**2*4097-1
        assert int(r["ternary_matches"])==sum(h["histogram"]) and int(r["box_matches"])==box["matches"]
        x=extracted.get(label,{})
        assert bool(sum(h["histogram"])) == bool(x)
        for col,ds in (("ternary",x.get("proper_divisors",[])),("box",box["factors"])):
            actual=sorted(set(map(int,ds)))
            rendered=sorted(map(int,filter(None,r[col+"_divisors"].split(","))))
            assert actual==rendered and int(r[col+"_split"])==int(bool(actual))
            for d in actual:split(n,d)
        if cohort=="hard":
            i=int(label.removeprefix("hard-"));assert n==hard[i] and r["name"]==names[i]["public_name"]
            assert hashlib.sha256(str(n).encode()).hexdigest()==names[i]["reference_decimal_sha256"]
        elif cohort=="solved":assert r["name"]==solved[n]
    assert (sum(int(r["ternary_split"]) for r in records),sum(int(r["box_split"]) for r in records))==(ternary_expected,box_expected)
for r in json.loads((root/"historical-splits.json").read_text()):
    n,p,q=map(int,(r["n"],r["p"],r["q"]));assert n==p*q;split(n,p);split(n,q)
g=json.loads((root/"grading"/"conditional-rsa250.json").read_text())
assert solved[int(g["n"])]=="RSA-250" and int(g["n"])==int(g["divisor"])*int(g["cofactor"])
split(int(g["n"]),int(g["divisor"]))
w={k:r for k,r in ((r["index"],r["result"]) for r in lines("user-rsa-geometric-interior-panel.jsonl"))}
for k in (0,27):w[k]=lines("user-rsa-geometric-expanded-"+str(k)+".jsonl")[-1]
assert set(w)==set(hard)
for k,r in w.items():
    assert int(r["product_gcd"])==gcd(int(r["product_hex"],16),hard[k])==1
    assert r["signed_interval_end"] >= 8053002240
    if k in (0,27):assert r["signed_interval_end"]==257697792000
hidden=json.loads((root/"grading"/"structured-witnesses.json").read_text())
assert hashlib.sha256(bytes.fromhex(hidden["seed"])).hexdigest()==hidden["commitment"]==load("class-three-prime-norm-commit.json")["seed_sha256"]
direct=load("class-three-prime-norm-cornacchia.json")
for rec in hidden["rows"]:
    n,p,q,u,v=map(int,(rec[z] for z in ("n","p","q","u","v")));e=rec["e"]
    assert p*q==n and p*u*u+q*v*v==4*30**e
    h=next(r for r in direct["hits"] if r["label"]==rec["label"])
    assert int(h["X"])==abs(p*u*u-q*v*v)//2 and int(h["Y"])==u*v and int(h["factor"]) in (p,q)
for cert in load("class-three-prime-norm-certificates.json")["factors"].values():
    assert cert["ecpp_valid"] and hashlib.sha256((receipts/cert["path"]).read_bytes()).hexdigest()==cert["sha256"]
for line in (root/"SHA256SUMS").read_text().splitlines():
    h,f=line.split("  ",1)
    assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
print("Verified 28 hard, 28 historical RSA, 16 fresh and 3 structured rows, the historical splits, the conditional RSA-250 product, all 28 wheel gcds, the planted witnesses and published receipt hashes.")
