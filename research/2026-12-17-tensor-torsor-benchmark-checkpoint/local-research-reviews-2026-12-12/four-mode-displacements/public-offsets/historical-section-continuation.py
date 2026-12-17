"""Receipt-only audit of one frozen continuation; never load arithmetic/private data."""
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import shlex
import subprocess
import tarfile

PINS = {
    "bundle/bundle-manifest.json": "38acad5a46bc76e6099743693e777a79d24d4554b94c8dbe8363e6eb8500061f",
    "bundle.tar.gz": "024a267091b14cb2f57d985c2b6ea41ec560cc7712f2d3dfd9c59f6637868ffc",
    "deployment-protocol.json": "5ebc92a88da64f3365a05cd91d05b1388a674ad0477f4f116c15e9e112089179",
    "deployment.json": "4d6157ca656e23c5875399898b90d1107ac2354d5bffa6c41aa4d2cbd3eacd6f",
    "collector-launch.json": "6dcaa3b981f05ac045a96c8f657e707fac4be4aa05e49ef69561d57c6b51c190",
    "independent-initial-execution-audit.json": "2d26ab754a5bc2255e127e07c7c7b58072dd7433b0f57137760da1d3dab87b00",
}
GRADER_SHA256 = "a3e6c368993d8a839f8970720f82d83d0ec2c41b6f4ed58e4687868db52372f9"
BUNDLE_FILES = {"run/public-inputs.json", "run/run-pilot.py", "supervise.py", "torsor-coordinate-jump.py", "torsor-coordinate-walk.py"}
PROTOCOL_FILES = {"continuation-plan.json", "deploy.py", "remote-bootstrap.py", "source.diff"}
TERMINAL_FILES = {"execution-launch.json", "pilot-calibration.json", "pilot-freeze.json", "pilot-rows.jsonl", "pilot-summary.json", "worker.log"}
COST_KEYS = ("shared_geometry_cpu_s", "multiply_cpu_s", "sections_cpu_s", "cell_compute_cpu_s")


def need(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def payload(path):
    need(not path.is_symlink(), "symlink evidence: " + path.name)
    return path.read_bytes()


def read(path):
    return json.loads(payload(path))


def epoch(value):
    stamp = datetime.fromisoformat(value)
    need(stamp.tzinfo is not None, "timestamp lacks timezone")
    return stamp.timestamp()


def local_collector_alive(folder, pid):
    need(type(pid) is int and pid > 0, "invalid collector PID")
    r = subprocess.run(["ps", "-p", str(pid), "-o", "command="], capture_output=True, text=True, timeout=5)
    argv = shlex.split(r.stdout.strip())
    return r.returncode == 0 and bool(argv) and Path(argv[0]).name.lower().startswith("python") and str(folder / "collect.py") in argv


def audit(folder, *, observed_now=None, collector_alive=None):
    """Optional observations support inert receipt fixtures, never worker execution."""
    folder = Path(folder).resolve()
    now = datetime.now(timezone.utc).timestamp() if observed_now is None else observed_now
    details = {"schema": "generated-section-continuation-accounting-v1", "private_grading_file_accessed": False,
        "scope": "Receipt integrity and recorded costs only; no arithmetic, remote access or worker/collector/grader import.",
        "timing_scope": {"soft_budget_seconds": 7200, "deadline_check": "between complete three-bound curve groups",
            "outer_termination_threshold_seconds": 7320, "supervisor_poll_seconds": 10, "termination_grace_seconds": 30,
            "hard_wall_ceiling_asserted": False, "scalar_cache": "Shared across ascending bounds within a curve; no per-section duplication.",
            "sections_cpu": "Joint sections and witness bookkeeping, not individual method timings.",
            "worker_cpu": "Child user+system CPU includes startup/calibration; runner CPU covers its timed loop. These totals overlap."}}

    def finish(state, **extra):
        details.update(extra)
        details["state"] = state
        return details

    missing = [name for name in PINS if not (folder / name).is_file()]
    if missing:
        return finish("awaiting_commitments", missing=missing)
    hashes = {name: digest(payload(folder / name)) for name in PINS}
    need(hashes == PINS, "frozen continuation commitment changed")
    details["artifact_sha256"] = hashes
    manifest, protocol, deployment, launch, initial = [read(folder / name) for name in
        ("bundle/bundle-manifest.json", "deployment-protocol.json", "deployment.json", "collector-launch.json", "independent-initial-execution-audit.json")]
    need(set(manifest["files"]) == BUNDLE_FILES and set(protocol["files"]) == PROTOCOL_FILES, "unexpected public source allowlist")
    members_wanted = {"bundle/bundle-manifest.json"} | {"bundle/" + name for name in BUNDLE_FILES}
    need(set(protocol["archive_members"]) == members_wanted, "archive member commitment differs")
    for name, wanted in protocol["files"].items():
        need(digest(payload(folder / name)) == wanted, "deployment source differs: " + name)
    for name, wanted in manifest["files"].items():
        need(digest(payload(folder / "bundle" / name)) == wanted, "bundle source differs: " + name)
    with tarfile.open(folder / "bundle.tar.gz", "r:gz") as archive:
        members = archive.getmembers()
        need(len(members) == len(members_wanted) and {m.name for m in members} == members_wanted and all(m.isfile() for m in members), "unexpected archive members/types")
        for member in members:
            need(archive.extractfile(member).read() == payload(folder / member.name), "archive/member bytes differ")
    for receipt in (protocol, deployment):
        need(receipt["archive_sha256"] == hashes["bundle.tar.gz"] and receipt["bundle_manifest_sha256"] == hashes["bundle/bundle-manifest.json"], "deployment bundle binding differs")
    need(deployment["bootstrap_sha256"] == protocol["files"]["remote-bootstrap.py"] and deployment["state"] == "supervisor_started", "deployment launch differs")
    plan = read(folder / "continuation-plan.json")
    need(plan["files"] == {k: v for k, v in manifest["files"].items() if k != "supervise.py"}, "plan sources differ")
    need(plan["prior_local_rows_sha256"] == digest(payload(folder.parent / "pilot-rows.jsonl")) and plan["prior_local_summary_sha256"] == digest(payload(folder.parent / "pilot-summary.json")), "prior pilot commitment differs")
    need(launch["deployment_sha256"] == hashes["deployment.json"], "collector launch deployment differs")
    for name, key in (("collect.py", "collector_sha256"), ("collector-qa.json", "collector_qa_sha256")):
        hashes[name] = digest(payload(folder / name))
        need(hashes[name] == launch[key], "launched collector source/QA differs: " + name)
    need(read(folder / "collector-qa.json")["state"] == "passed", "collector QA not passed")
    if (folder / "grade-results.py").is_file():
        hashes["grade-results.py"] = digest(payload(folder / "grade-results.py"))
        need(hashes["grade-results.py"] == GRADER_SHA256, "prepared continuation grader changed")
    details["deployment"] = {"supervisor_pid": deployment["supervisor_pid"], "supervisor_start_ticks": deployment["supervisor_start_ticks"], "collector_pid": launch["pid"], "remote_relative_path": deployment["remote_relative_path"]}
    if not (folder / "collector-state.json").is_file():
        return finish("awaiting_collector")
    state_bytes = payload(folder / "collector-state.json")
    state = json.loads(state_bytes)
    hashes["collector-state.json"] = digest(state_bytes)
    need(state["schema"] == "read-only-continuation-collector-v1" and state["pid"] == launch["pid"], "collector identity/schema differs")
    need(state["collector_sha256"] == launch["collector_sha256"] and state["deployment_sha256"] == hashes["deployment.json"], "collector state binding differs")
    need(state["remote_relative_path"] == deployment["remote_relative_path"] and state["remote_run_suffix"] == "bundle/run", "collector destination differs")
    need(state["poll_seconds"] == launch["poll_seconds"] == 60 and state["max_seconds"] == launch["monitoring_max_seconds"] == 10800, "collector schedule differs")
    age = now - epoch(state["updated_utc"])
    success_age = now - epoch(state["last_success_utc"]) if state.get("last_success_utc") else None
    alive = local_collector_alive(folder, state["pid"]) if collector_alive is None else collector_alive
    details["collector"] = {"state": state["state"], "pid": state["pid"], "local_command_present": alive,
        "updated_age_seconds": age, "last_success_age_seconds": success_age, "freshness_threshold_seconds": 195,
        "error": state.get("error"), "liveness_scope": "Local collector command and archived guest heartbeat; no direct guest probe."}
    run = folder / "mirror/run"
    needed = {"execution-launch.json", "pilot-calibration.json", "pilot-freeze.json", "pilot-rows.jsonl"}
    missing = sorted(name for name in needed if not (run / name).is_file())
    if missing:
        return finish("awaiting_mirror", missing=missing)
    frozen, calibration, execution_launch = [read(run / name) for name in ("pilot-freeze.json", "pilot-calibration.json", "execution-launch.json")]
    for name, wanted in initial["metadata_sha256"].items():
        need(name in needed and digest(payload(run / name)) == wanted, "initial metadata differs")
    need(execution_launch == initial["launch"] and execution_launch["bundle_manifest_sha256"] == hashes["bundle/bundle-manifest.json"] and execution_launch["supervisor_pid"] == deployment["supervisor_pid"] and execution_launch["pid"] == initial["worker"]["pid"], "execution launch differs")
    sources = {k: v for k, v in manifest["files"].items() if k not in {"supervise.py", "run/public-inputs.json"}}
    need(frozen["source_sha256"] == calibration["source_sha256"] == sources, "runtime sources differ")
    need(frozen["public_manifest_sha256"] == manifest["files"]["run/public-inputs.json"] and frozen["calibration_sha256"] == digest(payload(run / "pilot-calibration.json")) and calibration["checks_passed"] is True, "runtime manifest/calibration differs")
    need(frozen["input_names"] == plan["selected_inputs"] and frozen["seeds"] == list(range(4, 1028)) and frozen["a_values"] == [1, 2, 3, 5] and frozen["bounds"] == [255, 2047, 8191] and frozen["planned_cells"] == plan["planned_cells"] == 36864 and frozen["wall_budget_seconds"] == 7200 and frozen["deadline_check"] == "between complete three-bound curve groups", "frozen matrix/timing differs")
    raw_rows = payload(run / "pilot-rows.jsonl")
    initial_prefix = initial["row_prefix"]
    need(digest(raw_rows[:initial_prefix["bytes"]]) == initial_prefix["sha256"], "independently witnessed initial prefix changed or missing")
    need(set(state["prefixes"]) <= {"pilot-rows.jsonl", "worker.log"}, "unexpected collector prefix file")
    for name, prefix in state["prefixes"].items():
        # The launched collector intentionally withholds worker.log until closure.
        data = raw_rows if name == "pilot-rows.jsonl" else (payload(run / name) if (run / name).is_file() else b"")
        need(type(prefix["bytes"]) is int and 0 <= prefix["bytes"] <= len(data) and digest(data[:prefix["bytes"]]) == prefix["sha256"], "collector committed prefix differs: " + name)
    anchor = state["prefixes"]["pilot-rows.jsonl"]
    anchored = raw_rows[:anchor["bytes"]]
    need(not anchored or anchored.endswith(b"\n"), "collector anchor includes partial row")
    rows = [json.loads(line) for line in anchored.splitlines()]
    need(len(rows) == state["mirrored_complete_rows"], "collector anchored row count differs")
    planned = [(name, seed, a, bound) for seed in frozen["seeds"] for a in frozen["a_values"] for name in frozen["input_names"] for bound in frozen["bounds"]]
    identities = [tuple(row[key] for key in ("name", "seed", "a", "bound")) for row in rows]
    need(identities == planned[:len(rows)], "rows are not canonical frozen matrix prefix")
    public = read(folder / "bundle/run/public-inputs.json")
    inputs = {row["name"]: row for row in public["inputs"]}
    origins = set()
    for row in rows:
        need(all(type(row[k]) is int for k in ("seed", "a", "bound")), "noninteger matrix identity")
        need(row["input_sha256"] == inputs[row["name"]]["n_sha256"] and row["clock_sha256"] == frozen["clocks"][str(row["bound"])]["sha256"], "row input/clock binding differs")
        origin = (row["name"], row["seed"])
        need(row["origin_generation_charged"] is (origin not in origins), "duplicate/missing origin timing charge")
        origins.add(origin)
        for key in COST_KEYS:
            need(type(row[key]) in (float, int) and math.isfinite(row[key]) and row[key] >= 0, "invalid recorded timing")
        need(row["bound"] == 255 or row["shared_geometry_cpu_s"] == 0, "model timing charged again across bounds")
        need(row["cell_compute_cpu_s"] + 1e-6 >= math.fsum(row[k] for k in COST_KEYS[:3]), "cell timing smaller than included components")
    details["matrix"] = {"planned_cells": 36864, "anchored_complete_rows": len(rows), "complete_three_bound_groups": len(rows)//3,
        "rows_in_incomplete_group": len(rows)%3, "unobserved_cells": 36864-len(rows), "unanchored_mirror_bytes": len(raw_rows)-len(anchored),
        "row_prefix_sha256": digest(anchored), "initial_witnessed_prefix_retained": True}
    details["recorded_prefix_cpu_seconds"] = {key: math.fsum(row[key] for row in rows) for key in COST_KEYS}
    details["row_states"] = dict(Counter(row["state"] for row in rows))
    if "incomplete trailing record" in (state.get("error") or ""):
        return finish("partial_tail", reason="Collector retained complete rows and rejected terminal partial JSONL.")
    if not (run / "execution-receipt.json").is_file():
        if state["state"] in {"terminal_verified", "terminal_archived_worker_failure"}:
            return finish("awaiting_execution_receipt")
        if state["state"] in {"failed", "interrupted", "monitoring_timeout"}:
            return finish("collector_failed")
        if not alive:
            return finish("orphaned" if age > 195 else "recheck_pid")
        if age < -5 or age > 195 or success_age is None or success_age > 195:
            return finish("stale", reason="Collector or successful-transfer timestamp stale.")
        status = state.get("supervisor_status", {})
        if status.get("state") == "exited":
            return finish("awaiting_execution_receipt")
        if status.get("state") != "running":
            return finish("awaiting_supervisor_status")
        need(status["pid"] == execution_launch["pid"], "supervisor heartbeat worker PID differs")
        if now - epoch(status["utc"]) > 195:
            return finish("stale", reason="Archived supervisor heartbeat stale.")
        return finish("active", supervisor_status=status)
    execution = read(run / "execution-receipt.json")
    hashes["mirror/run/execution-receipt.json"] = digest(payload(run / "execution-receipt.json"))
    need(execution["schema"] == "research-process-execution-v1" and execution["state"] == "exited" and execution["pid"] == execution_launch["pid"] and execution["started_utc"] == execution_launch["started_utc"] and execution["bundle_manifest_sha256"] == hashes["bundle/bundle-manifest.json"], "execution receipt identity differs")
    details["execution"] = {key: execution[key] for key in ("exit_code", "termination", "supervisor_failure", "wall_seconds", "worker_user_cpu_seconds", "worker_system_cpu_seconds")}
    details["execution_outcome"] = ("outer_time_limit" if execution["termination"] == "outer_time_limit" else
        "worker_failed" if execution["exit_code"] != 0 or execution["termination"] is not None or execution["supervisor_failure"] is not None else "normal_exit_awaiting_research_receipts")
    need(set(execution["files_sha256"]) <= TERMINAL_FILES, "unexpected terminal file commitment")
    if raw_rows and not raw_rows.endswith(b"\n"):
        return finish("partial_tail", reason="Mirrored terminal rows have incomplete record.")
    missing = sorted(name for name in execution["files_sha256"] if not (run / name).is_file())
    if missing:
        return finish("awaiting_terminal_mirror", missing=missing)
    for name, wanted in execution["files_sha256"].items():
        if digest(payload(run / name)) != wanted:
            if state["state"] not in {"terminal_verified", "terminal_archived_worker_failure"}:
                return finish("awaiting_terminal_mirror", pending_file=name)
            raise ValueError("terminal archive bytes differ: " + name)
    if execution["termination"] == "outer_time_limit":
        return finish("outer_time_limit", reason="Planned supervisor termination; partial matrix remains ungraded.")
    if execution["exit_code"] != 0 or execution["termination"] is not None or execution["supervisor_failure"] is not None:
        return finish("worker_failed", reason="Exited is a process receipt, not successful research completion.")
    if "pilot-summary.json" not in execution["files_sha256"]:
        return finish("awaiting_terminal_summary")
    need(set(execution["files_sha256"]) == TERMINAL_FILES, "successful terminal file set incomplete")
    if len(anchored) != len(raw_rows) or state["state"] != "terminal_verified":
        return finish("awaiting_terminal_collector")
    validation = state.get("terminal_validation", {})
    need(validation["state"] == "terminal_verified" and validation["execution_receipt_sha256"] == hashes["mirror/run/execution-receipt.json"] and validation["verified_files_sha256"] == execution["files_sha256"], "collector terminal validation differs")
    summary = read(run / "pilot-summary.json")
    need(summary["freeze_sha256"] == digest(payload(run / "pilot-freeze.json")) and summary["rows_sha256"] == digest(raw_rows), "terminal summary binding differs")
    if summary["state"] not in {"complete", "wall_budget"} or summary["failure"] is not None or summary["source_hashes_unchanged"] is not True:
        return finish("worker_failed", reason="Runner summary reports failure or changed sources.")
    need(len(rows)%3 == 0 and summary["counts"] == dict(Counter(row["state"] for row in rows), completed_cells=len(rows)) and summary["planned_cells"] == 36864, "terminal counts/groups differ")
    need(summary["state"] != "complete" or len(rows) == 36864, "complete state lacks full matrix")
    need(summary["state"] != "wall_budget" or summary["wall_seconds"] >= 7200, "budget state predates soft cutoff")
    need(math.isclose(summary["sum_cell_compute_cpu_s"], details["recorded_prefix_cpu_seconds"]["cell_compute_cpu_s"], abs_tol=1e-6), "terminal cost total differs")
    hashes.update({"mirror/run/"+name: wanted for name, wanted in execution["files_sha256"].items()})
    grade_names = ("pilot-independent-grade.json", "independent-cost-grade.json", "grade-results.py", "grader-preparation.json", "grader-source.diff")
    missing = [name for name in grade_names if not (folder / name).is_file()]
    if missing:
        return finish("awaiting_grade", missing=missing)
    grade, cost, preparation = [read(folder / name) for name in (grade_names[0], grade_names[1], "grader-preparation.json")]
    for name in grade_names:
        hashes[name] = digest(payload(folder / name))
    need(hashes["grade-results.py"] == preparation["grader_sha256"] == GRADER_SHA256 and hashes["grader-source.diff"] == preparation["diff_sha256"], "terminal grader source differs")
    need(grade["schema"] == "synthetic-paired-sections-independent-grade-v1" and cost["schema"] == 1 and cost["kind"] == "generated-section-continuation-cost-grade", "continuation grade schema differs")
    need(grade["state"] == cost["state"] == "verified" and grade["run_state"] == summary["state"], "terminal grade state differs")
    for key, wanted in (("deployment_sha256", hashes["deployment.json"]), ("bundle_manifest_sha256", hashes["bundle/bundle-manifest.json"]), ("execution_receipt_sha256", hashes["mirror/run/execution-receipt.json"])):
        need(grade[key] == cost[key] == wanted, "terminal grade execution binding differs: " + key)
    for key, wanted in (("public_manifest_sha256", frozen["public_manifest_sha256"]), ("freeze_sha256", summary["freeze_sha256"]), ("rows_sha256", summary["rows_sha256"]), ("summary_sha256", execution["files_sha256"]["pilot-summary.json"]), ("grader_sha256", GRADER_SHA256)):
        need(grade[key] == wanted, "arithmetic receipt binding differs: " + key)
    need(grade["saved_generation_factors_sha256"] == public["grading_sha256"], "declared grading commitment differs")
    artifact_map = {name: execution["files_sha256"][name] for name in ("pilot-calibration.json", "pilot-freeze.json", "pilot-rows.jsonl", "pilot-summary.json")}
    artifact_map.update({"public-inputs.json": manifest["files"]["run/public-inputs.json"], "run-pilot.py": manifest["files"]["run/run-pilot.py"]})
    need(cost["artifact_sha256"] == artifact_map and cost["source_sha256"] == sources, "cost receipt source/artifact binding differs")
    models = len({(r["name"], r["seed"], r["a"]) for r in rows})
    section_count = sum(len(r.get("results", {})) for r in rows)
    witness_count = sum(len(r["witnesses"]) for r in rows)
    need(grade["verified_cells"] == cost["matrix"]["completed_cells"] == len(rows) and grade["verified_curve_models"] == cost["matrix"]["complete_curve_groups"] == models and grade["verified_section_gcds"] == section_count and grade["verified_witness_records"] == witness_count, "terminal grade counts differ")
    need(cost["matrix"]["planned_cells"] == 36864 and cost["matrix"]["not_started_cells"] == 36864-len(rows) and cost["matrix"]["state_counts"] == details["row_states"], "cost matrix counts differ")
    for key in COST_KEYS:
        need(math.isclose(cost["timings"][key], details["recorded_prefix_cpu_seconds"][key], abs_tol=1e-6), "cost grade timing sum differs")
    need(cost["timings"]["total_process_cpu_s"] == summary["total_process_cpu_s"] and cost["timings"]["wall_seconds"] == summary["wall_seconds"] and cost["timings"]["wall_budget_seconds"] == 7200, "cost grade summary timing differs")
    return finish("verified", verified_section_gcds=section_count, archived_witness_records=witness_count,
                  terminal_grade_scope="Separate bound arithmetic grade verified; this audit only validates receipt integrity and accounting.")
