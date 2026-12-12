"""Post-hoc full-profile count using only divisors exposed in the frozen point records."""
import hashlib
import json
import math
from pathlib import Path

folder = Path(__file__).resolve().parent
source = folder / "exhaustive_results.json"
data = json.loads(source.read_bytes())
result = {"input_sha256": hashlib.sha256(source.read_bytes()).hexdigest(), "panels": []}
for panel in data["panels"]:
    n = panel["N"]
    rows = [row for row in panel["six_prime_rectangles"] if row.get("channels")]
    observed = [math.gcd(z,n) for row in rows for q in row["channels"] for z in q["point"]]
    p = next(g for g in observed if 1 < g < n)
    primes = sorted([p,n//p])
    assert math.prod(primes) == n and primes[0] != primes[1]
    assert all(all(d % a for a in range(2,math.isqrt(d)+1)) for d in primes)
    groups = {"full": {"hits": 0, "rectangles": 0}, "other": {"hits": 0, "rectangles": 0}}
    labels = []
    for row in rows:
        profiles = [tuple(pow(v % d, (d-1)//2, d) for d in primes) for v in row["primes"]]
        assert profiles[:3] == profiles[3:]
        full = len(set(profiles)) == 1
        hit = any(1 < math.gcd(z,n) < n for q in row["channels"] for z in q["point"])
        key = "full" if full else "other"
        groups[key]["hits"] += int(hit)
        groups[key]["rectangles"] += 1
        labels.append({"center": row["b"], "s": row["s"], "v": row["v"],
                       "full_profile": full, "proper_coordinate": hit})
    result["panels"].append({"N":n,"primes_from_observed_gcd":primes,"groups":groups,"rows":labels})
print(json.dumps(result,indent=2))
