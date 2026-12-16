"""Verify frozen modulus-only evidence, save its payload digests and summarize the capped run."""

from collections import Counter
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
COHORTS = ("solved", "matched", "hard")
FROZEN = {
    "miller-relative-protocol.md": "604094da2656670ab27135d221480caf8a2296947b80cdc660d6aa325c3ec09d",
    "miller-relative-tensor.py": "f518f117ae19e9e834e87e2933550d0992e899067febc6e6e438fa67cadaa0ab"
}


def digest(p):
    return sha256((HERE / p).read_bytes()).hexdigest()


def main():
    files = {p:digest(p) for p in FROZEN}
    assert files==FROZEN
    results = {}
    for group in COHORTS:
        src = "six-isogeny-neighbor-inputs.json" if group=="matched" else "cf-qr-multiplier-panel-inputs.json"
        files[src] = digest(src)
        src_rows = {x["label"]:x["n"] for x in json.loads((HERE/src).read_text()) if x["cohort"]==group}
        paths = [f"miller-relative-{group}{ending}.jsonl" for ending in ("", "-lanes")]
        recs, lanes = [[json.loads(line) for line in (HERE/p).read_text().splitlines()] for p in paths]
        files.update({p:digest(p) for p in paths})
        assert len(recs)==len(lanes)==len(src_rows)==28
        assert [r["label"] for r in recs]==list(src_rows)
        assert [r["label"] for r in lanes]==list(src_rows)
        summary = {}
        for a,b in zip(recs,lanes):
            n=int(src_rows[a["label"]])
            assert a["n_sha256"]==sha256(str(n).encode()).hexdigest() and str(n)==b["n"]
            assert a["cohort"]==b["cohort"]==group
            for src_data in (a["curve_setup"],a["cayley_setup"]):
                for hit in src_data:
                    g=int(hit["factor"])
                    assert 1<g<n and n%g==0
            for s in ("curves","torus"):
                assert len(b[s])==24 and a[s]["masks"]==2**23
                for x,y in b[s]:
                    assert (int(x)**2-int(b["D"])*int(y)**2)%n==1
                for g in [a[s][key] for key in ("single","factor") if a[s][key] is not None]:
                    assert 1<int(g)<n and n%int(g)==0
        for s,field in (("curves","curve_setup"),("torus","cayley_setup")):
            summary[s]=dict(masks=sum(a[s]["masks"] for a in recs),
                setup_split_inputs=sum(bool(a[field]) for a in recs),
                single_split_inputs=sum(bool(a[s]["single"]) for a in recs),
                section_split_inputs=sum(bool(a[s]["factor"]) for a in recs),
                total_full_trace_intersections=sum(a[s]["full_trace_intersections"] for a in recs),
                half_trace_cardinalities=dict(Counter(str((a[s]["left_half_traces"],a[s]["right_half_traces"])) for a in recs)),
                powered_lane_cardinalities=dict(Counter(a[s]["distinct_powered_values"] for a in recs)),
                section_cpu_seconds=sum(a[s]["section_cpu"] for a in recs))
        summary["chart_attempts"]=[a["attempt"]+1 for a in recs]
        summary["curve_setup_cpu_seconds"]=sum(a["curve_setup_cpu"] for a in recs)
        summary["total_cpu_seconds"]=sum(a["total_cpu"] for a in recs)
        summary["total_wall_seconds"]=sum(a["total_wall"] for a in recs)
        results[group]=summary
    print(json.dumps(dict(sealed_utc=datetime.now(timezone.utc).isoformat(),cohorts=results,
                         sha256=files,per_cohort_rows=28,raw_powered_coordinates_validated=84*48),indent=2))


if __name__=="__main__":
    main()

