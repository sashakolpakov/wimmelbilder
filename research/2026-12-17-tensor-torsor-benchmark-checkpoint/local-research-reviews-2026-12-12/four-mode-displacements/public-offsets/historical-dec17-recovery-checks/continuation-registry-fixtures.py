"""Inert receipt mutations only. Never import/execute benchmark or grading code."""
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import runpy
import tempfile

HERE = Path(__file__).resolve().parent.parent
VERIFIER = HERE / "historical-section-continuation.py"
MODULE = runpy.run_path(str(VERIFIER))
SOURCE = HERE / "small-arse-curve-section-20261217/remote-continuation-20261217T161140Z"
sha = lambda value: hashlib.sha256(value).hexdigest()
read = lambda path: json.loads(path.read_bytes())


def save(path, value):
    path.write_text(json.dumps(value, sort_keys=True) + "\n")


names = set(MODULE["PINS"]) | MODULE["PROTOCOL_FILES"] | {"bundle/"+n for n in MODULE["BUNDLE_FILES"]}
names |= {"collect.py", "collector-qa.json", "collector-state.json", "grade-results.py", "grader-preparation.json", "grader-source.diff"}
names |= {"mirror/run/"+n for n in ("execution-launch.json", "pilot-freeze.json", "pilot-calibration.json", "pilot-rows.jsonl")}
snapshot = {name: (SOURCE/name).read_bytes() for name in names}
snapshot["mirror/run/pilot-rows.jsonl"] = b"".join(snapshot["mirror/run/pilot-rows.jsonl"].splitlines(keepends=True)[:168])
state = json.loads(snapshot["collector-state.json"])
state["mirrored_complete_rows"] = 168
state["prefixes"]["pilot-rows.jsonl"] = {"bytes": len(snapshot["mirror/run/pilot-rows.jsonl"]), "sha256": sha(snapshot["mirror/run/pilot-rows.jsonl"])}
snapshot["collector-state.json"] = json.dumps(state).encode()
NOW = MODULE["epoch"](state["updated_utc"])
pilot_snapshot = {name: (SOURCE.parent/name).read_bytes() for name in ("pilot-rows.jsonl", "pilot-summary.json")}
results = []


def terminal(folder, summary=False, code=0, termination=None, failure=None):
    run = folder/"mirror/run"
    launch = read(run/"execution-launch.json")
    raw = (run/"pilot-rows.jsonl").read_bytes()
    rows = [json.loads(line) for line in raw.splitlines()]
    if summary:
        save(run/"pilot-summary.json", {"schema":"synthetic-paired-sections-v1", "state":"wall_budget", "failure":None,
            "source_hashes_unchanged":True, "planned_cells":36864, "counts":dict(Counter(r["state"] for r in rows), completed_cells=len(rows)),
            "wall_seconds":7201, "total_process_cpu_s":math.fsum(r["cell_compute_cpu_s"] for r in rows)+1,
            "sum_cell_compute_cpu_s":math.fsum(r["cell_compute_cpu_s"] for r in rows), "freeze_sha256":sha((run/"pilot-freeze.json").read_bytes()), "rows_sha256":sha(raw)})
    (run/"worker.log").write_bytes(b"")
    files = {name:sha((run/name).read_bytes()) for name in MODULE["TERMINAL_FILES"] if (run/name).is_file()}
    execution = {"schema":"research-process-execution-v1", "state":"exited", "pid":launch["pid"], "started_utc":launch["started_utc"],
        "exit_code":code, "termination":termination, "supervisor_failure":failure, "wall_seconds":7202,
        "worker_user_cpu_seconds":100, "worker_system_cpu_seconds":1, "bundle_manifest_sha256":launch["bundle_manifest_sha256"], "files_sha256":files}
    save(run/"execution-receipt.json", execution)
    state = read(folder/"collector-state.json")
    if summary and code == 0 and termination is None and failure is None:
        state["state"] = "terminal_verified"
        state["terminal_validation"] = {"state":"terminal_verified", "execution_receipt_sha256":sha((run/"execution-receipt.json").read_bytes()), "verified_files_sha256":files}
    save(folder/"collector-state.json", state)


def state_change(folder, **changes):
    state = read(folder/"collector-state.json")
    state.update(changes)
    save(folder/"collector-state.json", state)


def row_change(folder, key, value):
    path = folder/"mirror/run/pilot-rows.jsonl"
    lines = path.read_bytes().splitlines(keepends=True)
    row = json.loads(lines[-1]); row[key] = value
    lines[-1] = (json.dumps(row, sort_keys=True)+"\n").encode()
    raw = b"".join(lines); path.write_bytes(raw)
    state = read(folder/"collector-state.json")
    state["prefixes"]["pilot-rows.jsonl"] = {"bytes":len(raw), "sha256":sha(raw)}
    save(folder/"collector-state.json", state)


def case(name, mutation, expected, **observations):
    with tempfile.TemporaryDirectory(prefix="continuation-receipt-qa-") as temp:
        root = Path(temp); folder = root/SOURCE.name
        for rel, value in snapshot.items():
            path = folder/rel; path.parent.mkdir(parents=True, exist_ok=True); path.write_bytes(value)
        for rel, value in pilot_snapshot.items():
            (root/rel).write_bytes(value)
        mutation(folder)
        try:
            result = MODULE["audit"](folder, observed_now=observations.get("now", NOW), collector_alive=observations.get("alive", True))
            observed = result["state"]
        except ValueError as error:
            observed = "rejected"
            result = {"error":str(error)}
        if observed != expected:
            raise AssertionError((name, expected, observed, result))
        results.append({"case":name, "expected":expected, "observed":observed, "passed":True})


case("valid_live_prefix", lambda p:None, "active")
case("missing_collector", lambda p:(p/"collector-state.json").unlink(), "awaiting_collector")
case("stale_collector", lambda p:None, "stale", now=NOW+400)
case("dead_recent_collector", lambda p:None, "recheck_pid", alive=False)
case("dead_stale_collector", lambda p:None, "orphaned", alive=False, now=NOW+400)
case("collector_failure", lambda p:state_change(p, state="failed", error="transport unavailable"), "collector_failed")
case("terminal_label_without_receipt", lambda p:state_change(p, state="terminal_verified"), "awaiting_execution_receipt")
case("changed_collector_source", lambda p:(p/"collect.py").write_bytes(b"changed"), "rejected")
case("changed_archive", lambda p:(p/"bundle.tar.gz").write_bytes(b"changed"), "rejected")
case("changed_grader_source", lambda p:(p/"grade-results.py").write_bytes(b"changed"), "rejected")
case("changed_matrix_seed", lambda p:row_change(p, "seed", 999), "rejected")
case("changed_input_binding", lambda p:row_change(p, "input_sha256", "0"*64), "rejected")
case("duplicate_origin_charge", lambda p:row_change(p, "origin_generation_charged", True), "rejected")
case("duplicate_geometry_charge", lambda p:row_change(p, "shared_geometry_cpu_s", 1), "rejected")
case("invalid_recorded_cpu", lambda p:row_change(p, "multiply_cpu_s", float("nan")), "rejected")
case("live_unanchored_partial_append", lambda p:(p/"mirror/run/pilot-rows.jsonl").open("ab").write(b"{"), "active")
case("collector_reports_terminal_partial_tail", lambda p:state_change(p, state="failed", error="Terminal JSONL has an incomplete trailing record; complete prefix retained"), "partial_tail")
case("exit_zero_without_summary", lambda p:terminal(p), "awaiting_terminal_summary")
case("outer_termination_preserved", lambda p:terminal(p, code=-15, termination="outer_time_limit"), "outer_time_limit")
case("nonzero_exit", lambda p:terminal(p, code=1), "worker_failed")
case("supervisor_failure_with_zero_child_exit", lambda p:terminal(p, failure="inert fixture failure"), "worker_failed")
case("normal_terminal_without_grades", lambda p:terminal(p, summary=True), "awaiting_grade", alive=False)


def terminal_append(folder, suffix):
    terminal(folder, summary=True)
    with (folder/"mirror/run/pilot-rows.jsonl").open("ab") as stream:
        stream.write(suffix)


def wrong_grade_binding(folder):
    terminal(folder, summary=True)
    grade = {"schema":"synthetic-paired-sections-independent-grade-v1", "state":"verified", "run_state":"wall_budget",
             "deployment_sha256":sha((folder/"deployment.json").read_bytes()),
             "bundle_manifest_sha256":sha((folder/"bundle/bundle-manifest.json").read_bytes()),
             "execution_receipt_sha256":"0"*64}
    cost = dict(grade, schema=1, kind="generated-section-continuation-cost-grade")
    save(folder/"pilot-independent-grade.json", grade)
    save(folder/"independent-cost-grade.json", cost)


case("terminal_partial_bytes", lambda p:terminal_append(p, b"{"), "partial_tail", alive=False)
case("terminal_byte_commitment_changed", lambda p:terminal_append(p, b" \n"), "rejected", alive=False)
case("grades_bind_wrong_execution", wrong_grade_binding, "rejected", alive=False)

report = {"schema":"continuation-registry-receipt-qa-v1", "state":"passed", "checked_utc":datetime.now(timezone.utc).isoformat(),
    "verifier_sha256":sha(VERIFIER.read_bytes()), "registry_sha256":sha((HERE/"historical-recollect.py").read_bytes()),
    "fixture_source_sha256":sha(Path(__file__).read_bytes()), "cases":results,
    "scope":"Temporary public 168-row receipt copies and synthetic process/summary metadata only. No worker/collector/grader execution, private file access, remote polling or live evidence edits.",
    "limitations":["Terminal arithmetic/cost receipts do not yet exist; positive final certification is not tested or asserted.", "Process liveness is injected for fixtures; the targeted registry check separately observes the actual collector command."]}
out = HERE/"historical-dec17-recovery-checks/continuation-registry-qa.json"
save(out, report)
print(json.dumps({"state":"passed", "cases":len(results), "receipt":str(out)}, sort_keys=True))
