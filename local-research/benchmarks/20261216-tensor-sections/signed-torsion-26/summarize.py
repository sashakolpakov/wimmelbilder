"""Aggregate the fixed schedule by unique input, keeping setup and tensor channels visible."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def results(rows):
    def real(r,arm): return r.get(arm,{}).get("hit")
    def before(r,i): return bool(r.get("initial") or r.get("setup") or r.get("singular",[[],[]])[i] or
                                  r.get("singleton",[[],[]])[i])
    return dict(inputs=len(rows),setup_common=sum(bool(r.get("initial") or r.get("setup")) for r in rows),
                singular=[sum(bool(r.get("singular",[[],[]])[i]) for r in rows) for i in (0,1)],
                singleton=[sum(bool(r.get("singleton",[[],[]])[i]) for r in rows) for i in (0,1)],
                independent_hits=[r["label"] for r in rows if real(r,"independent")],
                one_origin_hits=[r["label"] for r in rows if real(r,"one_origin")],
                independent_new_after_own_setup=[r["label"] for r in rows if real(r,"independent") and not before(r,0)],
                one_origin_new_after_own_setup=[r["label"] for r in rows if real(r,"one_origin") and not before(r,1)],
                independent_exclusive=[r["label"] for r in rows if real(r,"independent") and not real(r,"one_origin") and not(before(r,0) or before(r,1))],
                one_origin_exclusive=[r["label"] for r in rows if real(r,"one_origin") and not real(r,"independent") and not(before(r,0) or before(r,1))],
                raw_degenerate_events=sum(len([u for u in r.get('whole',[]) if u[0]=='original singular curve']) for r in rows),
                cpu=sum(r['cpu'] for r in rows),elapsed=sum(r['wall'] for r in rows),
                arm_cpu={k:sum(r[k]['cpu'] for r in rows if k in r) for k in ('independent','one_origin')},
                independent_prep_cpu=sum(r.get('prep_independent',0) for r in rows),
                combined_verified=sum(bool(real(r,"independent") or real(r,"one_origin") or before(r,0) or before(r,1)) for r in rows))


if __name__=='__main__':
    hard=[json.loads(l) for l in (HERE/'hard.jsonl').read_text().splitlines()]
    controls=[json.loads(l) for l in (HERE/'controls.jsonl').read_text().splitlines()]
    assert len(hard)==28 and len(controls)==18
    stats={name:results(rows) for name,rows in (('hard',hard),('ordinary',controls[:16]),('known',controls[16:]))}
    stats['sha256']={name:sha256((HERE/name).read_bytes()).hexdigest() for name in ('hard.jsonl','controls.jsonl','controls-grading.json')}
    (HERE/'summary.json').write_text(json.dumps(stats,indent=2)+'\n')
    print(json.dumps(stats))
