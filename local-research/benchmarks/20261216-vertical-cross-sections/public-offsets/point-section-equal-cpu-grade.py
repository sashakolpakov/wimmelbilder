"""Replay every positive at its recorded curve and grade paired outcomes."""
from collections import Counter
from hashlib import sha256
import importlib.util
import json
from math import comb
from pathlib import Path

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("bench",HERE/"point-section-equal-cpu.py")
bench=importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)


def main():
    raw=(HERE/"point-section-equal-cpu-rows.jsonl").read_bytes()
    rows=[json.loads(s) for s in raw.splitlines()]
    freeze=json.loads((HERE/"point-section-equal-cpu-freeze.json").read_text())
    assert [r["n"] for r in rows]==freeze["rows"]
    for name,h in freeze["hashes"].items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==h
    bench.CPU_SECONDS=3
    cells=Counter()
    cpu=Counter()
    replays=0
    for row in rows:
        n=int(row["n"])
        solvers=row["solvers"]
        cells[str(tuple(bool(solvers[str(k)]["factor"]) for k in (3,5)))]+=1
        for k,rec in solvers.items():
            cpu[k]+=rec["cpu"]
            if rec["factor"]:
                other=bench.run_solver(n,int(k))
                other["address"]=list(other["address"])
                for key in ("factor","stage","address","curve_index"):
                    assert rec[key]==other[key]
                replays+=1
    b,c=cells[str((True,False))],cells[str((False,True))]
    discordance_p=min(1.0,2*sum(comb(b+c,j) for j in range(min(b,c)+1))/2**(b+c))
    print(json.dumps(dict(sha256=sha256(raw).hexdigest(),ordered_arms=[3,5],cells=cells,
                          cpu_seconds=cpu,replayed_positive_runs=replays,
                          two_sided_exact_paired_p=discordance_p),indent=2))


if __name__=="__main__":
    main()
