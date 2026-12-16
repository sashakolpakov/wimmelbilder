"""Evaluate single-return equations at j=1728 using the public modulus only."""

from hashlib import sha256
from math import gcd
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
DEGREES = (3, 7, 11)
gp = "default(parisizemax,500000000);\n" + "\n".join(
    f"print(subst(subst(polmodular({degree}),x,1728),y,1728));" for degree in DEGREES
)
proc = subprocess.run(["gp", "-q", "-f"], input=gp+"\n", text=True, capture_output=True, check=True)
values = [int(v) for v in proc.stdout.splitlines()]
assert len(values) == len(DEGREES) and all(values)

panel = [
    (r["cohort"], r["label"], int(r["n"]))
    for r in json.loads((HERE/"cf-qr-multiplier-panel-inputs.json").read_text())
    if r["cohort"] in ("hard","solved")
]
panel += [
    (r["cohort"], r["label"], int(r["n"]))
    for r in json.loads((HERE/"six-isogeny-neighbor-inputs.json").read_text()) if r["cohort"] == "matched"
]
panel.append(("sanity","degree-3-return",143))
rows = []
for cohort, label, n in panel:
    common = [gcd(n, v) for v in values]
    rows.append(dict(cohort=cohort, label=label, modulus_sha256=sha256(str(n).encode()).hexdigest(),
                     gcds=[str(g) for g in common], factors=[str(g) for g in set(common) if 1<g<n and n%g==0]))
assert rows[-1]["gcds"][0] == "11"
summary = {cohort:sum(bool(r["factors"]) for r in rows if r["cohort"]==cohort) for cohort in ("solved","hard","matched","sanity")}
result = dict(degrees=DEGREES, values=[str(v) for v in values], splits=summary, rows=rows)
(HERE/"elliptic-composition-return-probe.json").write_text(json.dumps(result,indent=2)+"\n")
print(summary)

