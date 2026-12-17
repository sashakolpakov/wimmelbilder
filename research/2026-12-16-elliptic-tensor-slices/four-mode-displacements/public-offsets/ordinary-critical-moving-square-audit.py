"""Independently verify the interval and polynomial certificates. Optionally post-grade."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
STEM = "ordinary-critical-moving-square"


def ledger(name):
    raw = (HERE / name).read_bytes()
    return [json.loads(line) for line in raw.splitlines()], hashlib.sha256(raw).hexdigest()


def product_polynomial(combination, n, center):
    coeff = [0]*7
    for row, multiplier in enumerate(combination):
        order = min(3, row)
        offset = max(0, row-3)
        for j in range(order+1):
            coeff[offset+j] += (multiplier * n**(3-order) * math.comb(order, j)
                                * center**(order-j))
    assert any(coeff)
    return coeff


def run(keys=None):
    cross, known_hash = ledger("ordinary-critical-cross-slice-matched-hard.jsonl")
    public = json.loads((HERE/"ordinary-critical-cross-slice-freeze.json").read_text())["rows"]
    names = [v[1] for v in public]
    assert [r["n"] for r in cross] == [v[2] for v in public]
    hashes = {}
    queries = []
    expected = []
    min_ratio_bits = []
    lengths = []
    distinct_counts = []
    for suffix in ("", "-upper"):
        rows, hashes[suffix or "lower"] = ledger(STEM+suffix+"-matched-hard.jsonl")
        assert len(rows) == 28
        for base,row,label in zip(cross, rows, names):
            n, d, t = int(row["n"]), int(row["D"]), int(row["T"])
            assert row["n"] == base["n"] and row["D"] == base["D"]
            assert t**5 <= n < (t+1)**5
            floor = math.isqrt(n)
            band = (floor//2, floor) if not suffix else (floor+1,2*(floor+1))
            assert tuple(int(row[j]) for j in ("low","high")) == band
            lengths.append(math.log2(t+1))
            for name, tag in (("sum","A"),("difference","B")):
                anchor = int(base[tag]) % d
                section = row["sections"][name]
                assert int(section["x0"]) == anchor
                bounds = set()
                for sign in (-1,1):
                    lo,hi = sorted((sign*anchor, sign*(anchor+t)))
                    for k in range((band[0]-hi)//d-1,(band[1]-lo)//d+2):
                        left,right = max(band[0],lo+k*d),min(band[1],hi+k*d)
                        if left<=right:
                            bounds.add((sign,k,left,right))
                windows = section["windows"]
                assert len(windows) == len(bounds)
                for item in windows:
                    left,right = int(item["left"]),int(item["right"])
                    bounds.remove((item["sign"],item["k"],left,right))
                    coeff = product_polynomial(list(map(int,item["basis_combination"])),n,left)
                    norm = sum(abs(c)*t**i for i,c in enumerate(coeff))
                    assert norm == int(item["norm_l1"]) and norm < (floor//2)**3
                    assert right-left <= t and not item["factors"]
                    pol = "Pol(["+",".join(map(str,reversed(coeff)))+"])"
                    queries.append(f"print(select(z->denominator(z)==1,Vec(nfroots(,{pol}))));")
                    expected.append(sorted(map(int,item["integer_roots"])))
                assert not bounds
                if not suffix:
                    # Distinct usable coefficient ratios after squaring a cyclic interval.
                    overlap = sum(max(0,min(anchor+t,-anchor+k*d)-max(anchor,-anchor-t+k*d)+1)
                                  for k in range(4))
                    zero = int((-anchor)%d <= t)
                    distinct_counts.append(t+1-(overlap+zero)//2)
            if keys and not suffix:
                p,q = sorted(map(int,keys[label]))
                assert p*q==n and p>=floor//2 and q<=2*(floor+1)
                first = min((sign*r-int(base[tag])) % d
                            for r in (p,q) for sign in (-1,1) for tag in ("A","B"))
                assert first>t
                min_ratio_bits.append(math.log2(first/(t+1)))
    proc = subprocess.run(["gp","-fq"], input="\n".join(queries)+"\n", text=True,
                          capture_output=True, check=True)
    assert not proc.stderr and len(proc.stdout.splitlines()) == len(expected)
    assert [sorted(json.loads(line)) for line in proc.stdout.splitlines()] == expected
    result = dict(inputs=len(cross), public_coordinate_source_sha256=known_hash,
                  certificates_sha256=hashes, verified_polynomials=len(expected),
                  verified_integer_roots=sum(map(len, expected)),
                  log2_choices_per_anchor=[min(lengths),max(lengths)],
                  log2_distinct_unit_ratios_per_anchor=[math.log2(min(distinct_counts)),
                                                       math.log2(max(distinct_counts))])
    if keys:
        result["postgrade_min_log2_first_offset_over_tested_length"] = min(min_ratio_bits)
        result["postgrade_median_log2_first_offset_over_tested_length"] = (
            sum(sorted(min_ratio_bits)[13:15])/2)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--grade-keys", type=Path)
    args = parser.parse_args()
    keys = json.loads(args.grade_keys.read_text()) if args.grade_keys else None
    print(json.dumps(run(keys),indent=2))
