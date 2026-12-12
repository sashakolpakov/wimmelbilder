"""Unit-minor certificates and the exact class equalities implied by the shear rows."""
import json
import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path


def unit_pivots(rows):
    remaining = set(range(len(rows)))
    pivots = []
    while remaining:
        for column in range(len(rows[0])):
            users = [i for i in remaining if rows[i][column]]
            if len(users) == 1 and abs(rows[users[0]][column]) == 1:
                break
        else:
            return pivots
        row, = users
        pivots.append((row,column))
        remaining.remove(row)
    return pivots


def summarize(audit, panel):
    rows = audit["oriented_rows"]
    primes = audit["prime_labels"]
    pivots = unit_pivots(rows)
    assert len(pivots) == len(rows)
    arms = {}
    for arm in ("shear","baseline"):
        words = panel[arm]["words"]
        extra = sorted({w["label"] for w in words if w["label"] != 1}.difference(primes))
        coordinates = primes + extra
        positions = {p:i for i,p in enumerate(coordinates)}
        buckets = defaultdict(list)
        for i,w in enumerate(words):
            residue = [0]*len(coordinates)
            if w["exponent"]:
                residue[positions[w["label"]]] = w["exponent"]
            for r,c in pivots:
                coefficient = residue[c]*rows[r][c]
                if coefficient:
                    for k,x in enumerate(rows[r]):
                        residue[k] -= coefficient*x
            buckets[tuple(residue)].append(i)
        forced = {pair for b in buckets.values() for pair in combinations(b,2)}
        classified = {tuple(p["indices"]):p["category"] for p in panel[arm]["pairs"]}
        assert all(classified.get(pair) == "equal_class" for pair in forced)
        counts = Counter(cat for pair,cat in classified.items() if pair not in forced)
        arms[arm] = {"forced_pairs":len(forced),
                     "forced_indices":[list(pair) for pair in sorted(forced)],
                     "unexplained_by_rows":dict(sorted(counts.items()))}
    return {"index":audit["index"],"unit_pivots":[{"row":r,"prime":primes[c]} for r,c in pivots],
            "arms":arms}


if __name__ == "__main__":
    root, audit_file = map(Path,sys.argv[1:3])
    audits=json.loads(audit_file.read_text())
    print(json.dumps([summarize(a,json.loads((root/f"panel-{a['index']}/search.json").read_text()))
                      for a in audits],indent=2))
