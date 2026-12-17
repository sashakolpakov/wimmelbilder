"""Read-only recovery inventory. See historical-recollect.md."""
import argparse
from collections import Counter
from contextlib import closing
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import runpy
import shlex
import sqlite3
import stat
import subprocess
import sys
import time
import zlib

HERE = Path(__file__).resolve().parent
FIRST = HERE / "historical-dec17-remote-long"
ROLL = HERE / "historical-dec17-continuous"
GMP = HERE / "cpu-gmp-clock" / "full-row-replay"
PIN = HERE / "local-torsor-recovery-20261217T020518Z.json"
HELPER = HERE / "historical-interruption-check.py"
OK_STOPS = {"deadline", "verified_split"}


def read(path):
    if path.suffix in {".tmp", ".incoming"}:
        raise ValueError("temporary path")
    return json.loads(path.read_bytes())


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dbread(path):
    return closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True, timeout=3))


def epoch(value):
    return float(value) if isinstance(value, (float, int)) else datetime.fromisoformat(value).timestamp()


def heartbeat(value, tolerance, deadline=None):
    age = round(time.time() - epoch(value), 1)
    stale = age > tolerance or age < -60
    late = deadline is not None and time.time() > epoch(deadline) + tolerance
    return ("stale" if stale or late else "active"), dict(heartbeat_age_s=age, tolerance_s=tolerance,
                                                         past_deadline_with_grace=late)


def live_or_terminal(folder, status, beat, deadline, is_local=False):
    summary_path = folder / "summary.json"
    if not summary_path.exists():
        if status["state"] != "running":
            return ("awaiting_terminal_receipt" if status["state"] in OK_STOPS else "review"), {}
        result, details = heartbeat(beat, 180 if is_local else 600, deadline)
        if is_local:
            pid = status.get("pid") or status.get("supervisor_pid")
            try:
                os.kill(pid, 0)  # existence check only
            except ProcessLookupError:
                result = "orphaned" if result=="stale" else "recheck_pid"
                details["supervisor_present"] = False
            else:
                details["supervisor_present"] = True
        return result, details
    end = read(summary_path)
    need(end["state"] in OK_STOPS and not end.get("error") and not end.get("errors"), "terminal stop needs review")
    frozen = sha(folder / "freeze.json")
    if folder.name == "historical-rsa280-dec17":
        receipts = sorted((folder / "reports").glob("terminal-*.json"))
        if not receipts:
            return "awaiting_terminal_receipt", {}
        audit = read(receipts[-1])
        need(audit["kind"] == "terminal" and audit["terminal_state"] == end["state"] and
             audit["freeze_sha256"] == frozen and not audit["supervisor_error"], "terminal report mismatch")
        if end["state"] == "verified_split":
            ev = audit["terminal_replay_evidence"]
            need(ev["division_of_frozen_decimal"] and ev["supervisor_independent_replay"] and ev["replayed_checks"] > 0,
                 "terminal replay missing")
    else:
        path = folder / "terminal-audit.json"
        if not path.exists():
            return "awaiting_terminal_receipt", {}
        if folder == FIRST:
            if not (folder/"terminal-report.md").exists():
                return "awaiting_terminal_receipt", {}
            runpy.run_path(str(HERE / "historical-dec17-terminal-publication.py"))["extract"](folder)
            if end["state"] == "verified_split":
                win = read(folder/"winner.json")
                n = int(win["n"])
                for c in win["replay_checks"]:
                    f = int(c["divisor"])
                    need(1 < f < n and divmod(n,f)==(int(c["cofactor"]),0), "winner division mismatch")
        else:
            audit = read(path)
            need(audit["state"] == end["state"] and audit["freeze_sha256"] == frozen and
                 audit["sqlite_and_source_integrity_verified"] is True, "terminal audit mismatch")
            need(bool(audit["winner_records"]) == (end["state"] == "verified_split"), "winner count mismatch")
            for win in audit["winner_records"]:
                n = int(win["input_decimal"])
                need(win["clean_n_only_rerun"] and win["checks"], "missing replay")
                for c in win["checks"]:
                    f = int(c["proper_divisor"])
                    need(1 < f < n and n == f * int(c["cofactor"]) and c["division_remainder"] == 0, "division mismatch")
    return "sealed", {"terminal_state": end["state"]}


def local_run(name):
    folder = HERE / name
    matched = name == "linked-torsor-ten-hour"
    cfg = read(folder / "freeze.json")
    status = read(folder / "status.json")
    pinned = read(PIN)["runs"][name]["freeze_sha256"]
    need(sha(folder / "freeze.json") == pinned, "local freeze mismatch")
    need(not (folder/"terminal-audit-error.json").exists(), "terminal observer reported an error")
    with dbread(folder / "trials.sqlite3") as db:
        db.execute("begin")
        need(db.execute("pragma quick_check").fetchall() == [("ok",)], "quick_check failed")
        key = "task" if matched else "id"
        count, low, high = db.execute(f"select count(*),min({key}),max({key}) from trials").fetchone()
        # Both primary keys are unique. This equality tests all IDs from zero.
        need(count == 0 or (low == 0 and high + 1 == count), "gap in started IDs")
        states = dict(db.execute("select state,count(*) from trials group by state"))
        if matched:
            retries = db.execute("select coalesce(sum(max(attempts-1,0)),0) from trials").fetchone()[0]
        else:
            retries = db.execute("select count(*)-count(distinct task) from trials").fetchone()[0]
            need(not db.execute("select 1 from trials where task<>28*(?+id) limit 1", (cfg["seed_start"],)).fetchone(),
                 "historical task map mismatch")
    stamp = status.get("updated_utc", status.get("utc"))
    end = status.get("deadline_utc", cfg.get("deadline_utc"))
    state, data = live_or_terminal(folder, status, stamp, end, True)
    if retries or set(states) - {"running", "clear", "hit", "interrupted"} or status.get("errors") or status.get("error"):
        state = "review"
    if states.get("interrupted") and state == "active":
        state = "review"
    return state, dict(data, rows=count, contiguous=True, states=states, retries=retries,
                       retry_measure="recorded_attempts" if matched else "duplicate_task_ids_only",
                       freeze_sha256=pinned, deadline_utc=end, workers=cfg["workers"])


def first_block():
    status = read(FIRST / "status.json")
    replication = read(FIRST / "replication.json")
    pinned = read(HERE/"historical-dec17-interruption-audit.json")
    need(sha(FIRST/"freeze.json")==replication["source_freeze_sha256"]==pinned["live_freeze_sha256"], "remote freeze mismatch")
    for folder, entries in pinned["prior_pilot_files_hashed"].items():
        for filename, digest in entries.items():
            need(sha(HERE/folder/filename)==digest, "sealed pilot byte mismatch")
    for name, rec in pinned["recovered_files"].items():
        path = HERE/name
        need(path.stat().st_size==rec["bytes"] and sha(path)==rec["sha256"], "recovered artifact mismatch")
    helper = runpy.run_path(str(HELPER))
    hist = helper["fingerprint"](FIRST/"trials.sqlite3", {k:c-1 for k,c in pinned["common_counts"].items()})
    need(hist["common_sha256"]==pinned["common_sha256"], "previously agreed prefix changed")
    latest = helper["fingerprint"](FIRST/"trials.sqlite3", replication["last_contiguous_ordinal"])
    state, data = live_or_terminal(FIRST, status, status["utc_epoch"], status["deadline"])
    mirror, timing = heartbeat(replication["utc_epoch"], 600)
    if state=="active" and mirror=="stale":
        state = "stale"
    if status.get("error") or any(s in {"retry","error"} for _,s,_ in latest["ledger_states"]):
        state = "review"
    data["candidate_receipt_present"]=(FIRST/"candidate.json").is_file()
    data["winner_receipt_present"]=(FIRST/"winner.json").is_file()
    data["mirrored_hit_rows"]=sum(n for _,s,n in latest["ledger_states"] if s=="hit")
    data["continuation_manifest_present"]=(FIRST/"cpu-clock-continuation.json").is_file()
    if (data["candidate_receipt_present"] or data["mirrored_hit_rows"]) and not data["winner_receipt_present"]:
        state="candidate_readback_due"
    release = HERE/"historical-continuous-gmp-deployment.json"
    if release.exists():
        observed = read(release)
        data["supervisor_pid_matches_first_block_at_dispatcher_reload"] = (
            status.get("supervisor_pid")==observed["main_supervisor_pid"])
    return state, dict(data, mirror_age_s=timing["heartbeat_age_s"], checked=latest["rows_checked"],
                       previously_agreed_utc=pinned["utc"], pinned_prefix_sha256=hist["common_sha256"],
                       current_local_prefix_sha256=latest["common_sha256"],
                       deadline_utc=datetime.fromtimestamp(status["deadline"], timezone.utc).isoformat())


def guest():
    config = Path.home()/".config/rumor/historical-recollect.json"
    settings = {}
    if config.exists():
        info = config.lstat()
        need(stat.S_ISREG(info.st_mode) and stat.S_IMODE(info.st_mode)==0o600 and info.st_uid==os.getuid(),
             "private guest settings require a caller-owned mode-0600 regular file")
        settings = read(config)
        need(set(settings)=={"ssh_alias","guest_dir"}, "unexpected private guest settings fields")
    host = os.environ.get("RUMOR_RECOLLECT_SSH_ALIAS", settings.get("ssh_alias"))
    root = os.environ.get("RUMOR_RECOLLECT_GUEST_DIR", settings.get("guest_dir"))
    if not host and not root:
        return "offline", {"fallback":"locally rehashed mirrored prefix and previous guest commitment"}
    need(host and root and not host.startswith("-") and not any(ch.isspace() for ch in host), "invalid private guest settings")
    # Calling run() avoids the legacy script's CLI output files. A subprocess keeps
    # remote stderr/tracebacks and access identifiers out of the public inventory.
    code = ("import json,os,runpy,sys; a=runpy.run_path(sys.argv[1])['run']("
            "os.environ['RUMOR_RECOLLECT_SSH_ALIAS'],os.environ['RUMOR_RECOLLECT_GUEST_DIR']); "
            "print(json.dumps({'counts':a['common_counts'],'sha256':a['common_sha256'],'observed_utc':a['utc'],'ledger_states':a['remote_states_at_check']}))")
    env = dict(os.environ,RUMOR_RECOLLECT_SSH_ALIAS=host,RUMOR_RECOLLECT_GUEST_DIR=root)
    try:
        ans = subprocess.run([sys.executable,"-IB","-c",code,str(HELPER)],env=env,capture_output=True,timeout=150)
    except subprocess.TimeoutExpired:
        return "offline", {"fallback":"local mirror checks available"}
    if ans.returncode:
        if b"returned non-zero exit status 255" in ans.stderr or b"TimeoutExpired" in ans.stderr:
            return "offline", {"fallback":"preserved local mirror checks"}
        return "review", {"failure":"guest comparison or local checkpoint validation failed"}
    result = json.loads(ans.stdout)
    # The dispatcher writes its header once per two-hour active block. That
    # block's own ten-second heartbeat is current while run_block() is waiting.
    probe = """
import hashlib, json, os, time
from datetime import datetime
from pathlib import Path
result = {}
for name, path in [('first','historical-long/status.json'),('dispatcher','historical-continuous/status.json'),
                   ('gmp','cpu-gmp-clock/full-row-replay/status.json')]:
    p = Path(path)
    if not p.exists():
        continue
    j = json.loads(p.read_bytes())
    if name=='first':
        result['first_block_receipts']={
            'candidate':(p.parent/'candidate.json').is_file(),'winner':(p.parent/'winner.json').is_file(),
            'error_reported':bool(j.get('error')),'continuation_manifest':(p.parent/'cpu-clock-continuation.json').is_file()}
    if j['state'] not in ('running','following_first_block'):
        result[name] = {'state':'terminal_or_idle'}
        continue
    pid = j.get('supervisor_pid',j.get('pid'))
    beat = j.get('utc_epoch',j.get('utc'))
    if name=='dispatcher' and j.get('active'):
        active = p.parent/j['active']/'status.json'
        if active.is_file():
            beat = json.loads(active.read_bytes())['utc']
    sec = datetime.fromisoformat(beat).timestamp() if isinstance(beat,str) else beat
    try:
        os.kill(pid,0)
        exists=True
    except ProcessLookupError:
        exists=False
    result[name] = {'pid_present':exists,'heartbeat_age_s':round(time.time()-sec,1)}
installed={}
for name in ('historical-tensor-ten-hour-report.py','historical-cycle-terminal-report.py'):
    reporter=Path(name)
    if reporter.is_file():
        installed[name]=hashlib.sha256(reporter.read_bytes()).hexdigest()
result['reporter_sha256']=installed
handoff_pid=Path('cpu-gmp-clock/handoff/pid')
if handoff_pid.is_file():
    finished=Path('historical-continuous-handoff-gmp.json')
    if finished.is_file() and finished.stat().st_size>0:
        result['gmp_handoff']={'state':'guest_receipt_present'}
    else:
        realpid=int(handoff_pid.read_text().strip())
        try:
            os.kill(realpid,0)
            live=True
        except ProcessLookupError:
            live=False
        log=handoff_pid.with_name('run.log')
        last=max(handoff_pid.stat().st_mtime,log.stat().st_mtime if log.is_file() else 0)
        result['gmp_handoff']={'pid_present':live,'heartbeat_age_s':round(time.time()-last,1)}
print(json.dumps(result))
"""
    cmd = "cd "+shlex.quote(root)+" && ./venv/bin/python -IB -"
    try:
        live = subprocess.run(["ssh","-o","BatchMode=yes","-o","ConnectTimeout=8",host,cmd],
                              input=probe.encode(),capture_output=True,timeout=20)
    except subprocess.TimeoutExpired:
        live = None
    if live is None or live.returncode:
        result["process_probe"]="unavailable"
        return "partial", result
    result["processes"]=json.loads(live.stdout)
    installed=result["processes"].pop("reporter_sha256",{})
    baseline=read(HERE/"historical-dec17-recovery-checks/backend-terminal-report-control.json")["source_sha256"]
    names=("historical-tensor-ten-hour-report.py","historical-cycle-terminal-report.py")
    result["terminal_reporters_match_backend_timing_QA"]={name:installed.get(name)==baseline[name] for name in names}
    result["installed_reporter_sha256"]=installed
    for name, info in result["processes"].items():
        limit=1800 if name in {"gmp","gmp_handoff"} else 600
        if info.get("pid_present") is False:
            return ("orphaned" if info["heartbeat_age_s"]>limit else "recheck_pid"), result
        if info.get("heartbeat_age_s",0)>limit:
            return "stale", result
    return "verified", result


def rolling():
    s = read(ROLL / "status.json")
    blocks = sorted(p for p in ROLL.glob("block-*") if re.fullmatch(r"block-\d{5,}",p.name))
    closed = []
    for i,p in enumerate(blocks,1):
        need(int(p.name[6:]) == i, "missing mirrored block number")
        if not (p/"verified-summary.json").exists():
            continue
        need(read(p/"verified-summary.json")==read(p/"summary.json"), "block summary mismatch")
        audit = read(p/"terminal-audit.json")
        need(audit["summary_counts_verified"] and audit["sqlite_integrity"]=="ok", "unvalidated block seal")
        if read(p/"summary.json")["state"]=="verified_split":
            winner=read(p/"winner.json")
            spec=read(p/"freeze.json")
            n=int(winner["n"])
            need(any(str(x["n"])==str(n) for x in spec["inputs"]) and winner["replay_checks"],
                 "rolling winner missing or unregistered")
            for c in winner["replay_checks"]:
                f=int(c["divisor"])
                need(1<f<n and divmod(n,f)==(int(c["cofactor"]),0), "rolling winner division mismatch")
        closed.append(i)
    beat = s["utc"]
    active = s.get("active")
    if active and re.fullmatch(r"block-\d{5,}",active) and (ROLL/active/"status.json").is_file():
        beat = read(ROLL/active/"status.json")["utc"]
    state, data = heartbeat(beat, 600)
    if s["state"]=="all_inputs_split":
        state = "awaiting_terminal_receipt" if len(closed)!=len(blocks) else "sealed"
    elif s["state"] not in {"following_first_block", "running"}:
        state = "review"
    elif state=="active" and s["state"]=="following_first_block":
        state = "waiting_first_block"
    elif state=="active" and (not blocks or s.get("active")!=blocks[-1].name):
        state = "awaiting_mirror"
    facts = dict(data, dispatcher_state=s["state"], mirrored_blocks=len(blocks), sealed_blocks=len(closed),
                 active_block=s.get("active",s.get("block")))
    if active and re.fullmatch(r"block-\d{5,}",active) and (ROLL/active/"freeze.json").is_file():
        frozen = read(ROLL/active/"freeze.json")
        facts["active_freeze_sha256"]=sha(ROLL/active/"freeze.json")
        facts["frozen_clock_backend"]=frozen.get("policy",{}).get("cpu_clock","reference")
        facts["frozen_dispatcher_sha256"]=frozen.get("queue_sha256")
    return state, facts


def gmp():
    ledger = GMP / "rows.jsonl"
    status = read(GMP/"status.json") if (GMP/"status.json").is_file() else {}
    raw = ledger.read_bytes() if ledger.exists() else b""
    lines = raw.splitlines(keepends=True)
    partial = bool(lines and not lines[-1].endswith(b"\n"))
    if partial:
        lines.pop()
    expected = {(l,i,"gmp") for l in ("RSA-250","RSA-280") for i in range(3)} | {("RSA-250",i,"reference") for i in range(3)}
    keys = set()
    checked_sections = 0
    with dbread(FIRST/"trials.sqlite3") as db:
        db.execute("begin")
        for line in lines:
            r = json.loads(line)
            key = (r["input"],r["seed"],r["backend"])
            need(key in expected and key not in keys and r["verified"] is True, "unexpected or duplicate replay row")
            rec = db.execute("select ord,state,payload from trials where kind='tensor' and label=? and seed=?",key[:2]).fetchone()
            need(rec is not None and rec[:2]==(r["original_ord"],r["original_state"])
                 and hashlib.sha256(rec[2]).hexdigest()==r["original_payload_sha256"], "replay source mismatch")
            orig = json.loads(zlib.decompress(rec[2])); result = r["result"]
            tests = {k:[*v[:3],v[4]] for k,v in orig["tests"].items()}
            need(result["coordinate_hash"]==orig["coordinate_hash"] and result["bound"]==orig["B1"]
                 and result["seed"]==key[1] and result["hits"]==orig["hits"] and result["tests"]==tests
                 and len(tests)==r["verified_sections"], "full row arithmetic mismatch")
            keys.add(key)
            checked_sections += len(tests)
    state = "awaiting_mirror"
    if status.get("state")=="complete":
        need(len(keys)==status["total"]==status["completed"]==len(expected) and not partial, "incomplete sealed replay")
        if not (GMP/"grade.json").exists():
            state = "awaiting_grade"
        else:
            grade = read(GMP/"grade.json")
            need(grade["rows_sha256"]==hashlib.sha256(raw).hexdigest() and grade["replications"]==len(keys)
                 and grade["section_records_compared"]==checked_sections, "full-row grade mismatch")
            state = "verified"
    elif status.get("state")=="running":
        state, _ = heartbeat(status["utc_epoch"],1800)
    elif status:
        state = "review"
    elif keys or partial:
        state = "partial"
    return state, dict(checked=len(keys),expected=len(expected),matched_sections=checked_sections,partial_final_line=partial,
                       fallback="sealed register validation in cpu-gmp-clock/linux-build.json")


def decoder_fixture():
    path = GMP/"positive-grade.json"
    if not path.exists():
        return "awaiting_grade", {"fallback":"known-control arithmetic fixtures"}
    j = read(path)
    frozen, dispatch = j["frozen_rows"],j["dispatcher_rows"]
    need(len(frozen)==4 and len(dispatch)==2,"incomplete decoder controls")
    nsections = 0
    positives = 0
    for row in [*frozen,*dispatch]:
        need(row["reference_and_gmp_match"] is True,"decoder fixture mismatch")
        n = int(row["modulus"])
        nsections += len(row["sections"])
        hits = {(tag,int(d)) for tag,d in row["hits"]}
        need(all(1<d<n and n%d==0 for _,d in hits),"fixture division failed")
        for tag,(_,_,_,witness) in row["sections"].items():
            if witness is not None:
                d,x,y = map(int,witness)
                need((tag,d) in hits and math.gcd(x-y,n)==d,"fixture section mismatch")
                positives += 1
    need(positives>0 and all(r["confirmed_backend"]=="gmp" and r["isolated_python"] for r in dispatch),
         "positive decoder replay missing")
    return "verified", {"fixture_rows":len(frozen),"dispatcher_rows":len(dispatch),
                        "checked_sections":nsections,"positive_witness_sections":positives,"sha256":sha(path)}


def validations():
    p = HERE/"historical-cm-model-release.json"; pins = read(p)
    for k,f in [("driver_sha256","historical-cm-isogeny-step.py"),("verifier_sha256","historical-cm-isogeny-step-check.py"),
                ("receipt_sha256","historical-cm-isogeny-step-release.json"),("receipt_sha256","historical-cm-isogeny-guest-check.json")]:
        need(sha(HERE/f)==pins[k],"CM release mismatch")
    hand = read(HERE/"historical-continuous-handoff-isogeny.json")
    need(read(HERE/"historical-cm-isogeny-guest-check.json")["status"]=="pass" and
         hand["sealed_report_integrity"]=="ok" and hand["resumed_closed_deadline_added_rows"]==0, "handoff check failed")
    linux = read(HERE/"cpu-gmp-clock/linux-build.json")
    need(linux["observed_guest_registers_equal"]==16 and linux["second_cross_build_byte_identical"] is True, "register check failed")
    # grade() is the read-only half of the first-384 timing script.
    timing = runpy.run_path(str(HERE/"historical-first384-timing.py"))["grade"]()
    need(timing==read(FIRST/"first384-timing.json"), "timing grade or payload commitments changed")
    return "verified", dict(guest_registers=16, timing_batches=timing["rows_per_input"]*len(timing["inputs"]),
                            cm_guest_receipt_sha256=pins["receipt_sha256"], smoke_counts=hand["completed"])


def gc_pair(path):
    if not path.exists():
        return "awaiting_receipt", {"fallback":"first384-timing.json remains the measured comparison baseline"}
    rows=read(path)
    need(isinstance(rows,list) and rows,"empty GC diagnostic")
    seen = set()
    with dbread(FIRST/"trials.sqlite3") as db:
        for r in rows:
            key = (r["input"],r["seed"],r["explicit_collection"])
            need(key not in seen and type(key[2]) is bool and r["matches_frozen_arithmetic"] is True,"GC replay mismatch")
            seen.add(key)
            payload = db.execute("select payload from trials where kind='tensor' and label=? and seed=?",key[:2]).fetchone()
            original = json.loads(zlib.decompress(payload[0]))
            need(r["coordinate_sha256"]==original["coordinate_hash"] and r["bound"]==original["B1"],"GC source mismatch")
    wanted = {("RSA-250",seed,on) for seed in range(3) for on in (False,True)}
    need(seen<=wanted,"unexpected GC diagnostic case")
    return "verified" if seen==wanted else "partial", {"sha256":sha(path),"matched_runs":len(seen),"target_runs":len(wanted)}


def comparison(supplement=False):
    name = "rsa250-four-axis-scale-product" if supplement else "rsa250-four-axis-comparison-cost"
    path = HERE/(name+".json")
    if not path.exists():
        return "awaiting_receipt", {"fallback":"paired first384 table"}
    j = read(path)
    need(j["freeze_sha256"]==sha(FIRST/"freeze.json"),"comparison freeze mismatch")
    if supplement:
        need(sha(HERE/(name+".py"))==j["source_sha256"]
             and sha(HERE/"rsa250-four-axis-comparison-cost.py")==j["common_timing_source_sha256"],"comparison source mismatch")
        cases = ("external4/norm","external4/native","external4/lower_norm")
        repetitions = j["repeats"]
    else:
        need(all(sha(HERE/k)==v for k,v in j["source_sha256"].items()),"comparison source mismatch")
        cases = j["cases"]
        repetitions = j["per_method_repeats"]
    seen = set()
    with dbread(FIRST/"trials.sqlite3") as db:
        for r in j["rows"]:
            seed = r["seed"]
            need(seed not in seen and r["verified"] is True,"unverified comparison row")
            seen.add(seed)
            ordinal,raw = db.execute("select ord,payload from trials where kind='tensor' and label='RSA-250' and seed=?",(seed,)).fetchone()
            orig = json.loads(zlib.decompress(raw))
            expected = [[*orig["tests"][k][:3],orig["tests"][k][4]] for k in cases]
            need(r["geometry"]["matched_all_eight_axes_hash"] is True and
                 ordinal==r.get("ordinal",r.get("original_ordinal")) and hashlib.sha256(raw).hexdigest()==r["original_payload_sha256"] and
                 r["coordinate_hash"]==orig["coordinate_hash"] and r.get("original_outcomes",r.get("outcomes"))==expected and
                 set(r["repeats"])==set(j["methods"]) and all(len(x)==repetitions for x in r["repeats"].values()),
                 "comparison outcome mismatch")
    if j["complete"]:
        need(seen==set(j["scheduled_seeds"]) and len(seen)==3,"incomplete comparison receipt")
        state = "verified"
    else:
        state, _ = heartbeat(path.stat().st_mtime,1800)
        if state=="active":
            state="in_progress_receipt"
    metrics = {"complete":j["complete"],"checked_clocks":len(seen),"scheduled":len(j["scheduled_seeds"])}
    if j["complete"] and supplement:
        metrics["median_section_cpu_ms_by_clock"]={
            str(r["B1"]):{name:round(values["median_cpu_ms"],3) for name,values in r["summary"].items()}
            for r in j["rows"]}
    return state, metrics


def gmp_handoff():
    path=HERE/"historical-continuous-handoff-gmp.json"
    if not path.exists():
        return "awaiting_integration", {"fallback":"check the independently validated GMP full-row replay"}
    j=read(path)
    required = {"cpu_clock_backend","exact_profile_replays",
                "resumed_closed_deadline_added_rows","sealed_report_integrity","source_sha256","gmp_sources","completed"}
    if required-set(j):
        return "awaiting_grade", {"receipt_present":True,"missing_fields":sorted(required-set(j))}
    need(j["cpu_clock_backend"]=="gmp" and j["exact_profile_replays"]==2 and j["resumed_closed_deadline_added_rows"]==0 and
         j["sealed_report_integrity"]=="ok" and isinstance(j["completed"],dict) and sum(j["completed"].values())>0,
         "GMP isolated handoff acceptance failed")
    need(isinstance(j["gmp_sources"],dict) and j["gmp_sources"] and re.fullmatch(r"[0-9a-f]{64}",j["source_sha256"]),
         "GMP handoff source commitments missing")
    release=read(HERE/"cpu-gmp-clock/release.json")
    current_source_matches = j["source_sha256"]==sha(HERE/"historical-continuous.py")
    deployment_path = HERE/"historical-continuous-gmp-deployment.json"
    deployed_source_matches = False
    if deployment_path.is_file():
        deployed=read(deployment_path)
        deployed_source_matches=(j["source_sha256"]==deployed["source_sha256"] and
                                 deployed["gmp_release_sha256"]==sha(HERE/"cpu-gmp-clock/release.json"))
    need((current_source_matches or deployed_source_matches) and j["gmp_sources"]==release["files"] and
         release["full_rows_grade_sha256"]==sha(GMP/"grade.json") and release["positive_grade_sha256"]==sha(GMP/"positive-grade.json"),
         "GMP release provenance mismatch")
    binary = read(HERE/"cpu-gmp-clock/linux-build.json")["sha256"]["clock"]
    missing = []
    for name,digest in j["gmp_sources"].items():
        rel = Path(name)
        need(not rel.is_absolute() and ".." not in rel.parts and re.fullmatch(r"[a-f0-9]{64}",digest),
             "invalid relative GMP artifact commitment")
        path = HERE/rel
        if path.is_file():
            need(sha(path)==digest,"GMP handoff dependency changed")
        elif digest!=binary:
            missing.append(name)
    if missing:
        return "awaiting_grade",{"missing_dependency_count":len(missing)}
    need(gmp()[0]=="verified" and decoder_fixture()[0]=="verified","referenced GMP acceptance evidence missing")
    return "verified", {"scope":"isolated handoff","receipt_sha256":sha(path=HERE/"historical-continuous-handoff-gmp.json"),
                        "historical_replays":6,"profile_replays":2,"current_dispatcher_source_matches":current_source_matches,
                        "deployment_receipt_source_matches":deployed_source_matches}


def dispatcher_reload():
    path = HERE/"historical-continuous-gmp-deployment.json"
    if not path.is_file():
        return "awaiting_receipt", {}
    release = read(path)
    handoff = read(HERE/"historical-continuous-handoff-gmp.json")
    need(release["previous_dispatcher_pid"]!=release["current_dispatcher_pid"] and
         release["state"]=="following_first_block" and re.fullmatch(r"[a-f0-9]{64}",release["source_sha256"]) and
         release["gmp_release_sha256"]==sha(HERE/"cpu-gmp-clock/release.json"),"dispatcher reload commitment mismatch")
    queue=read(ROLL/"status.json")
    first=read(FIRST/"status.json")
    details=dict(scope="idle rolling dispatcher reload",source_sha256=release["source_sha256"],
                 original_first_block_supervisor_observed=first.get("supervisor_pid")==release["main_supervisor_pid"],
                 reloaded_dispatcher_observed=queue.get("pid")==release["current_dispatcher_pid"],
                 receipt_sha256=sha(path),latest_handoff_source_matches=(release["source_sha256"]==handoff["source_sha256"]))
    subsequent=HERE/"historical-continuous-registered-deployment.json"
    if subsequent.is_file():
        newer=read(subsequent)
        if newer.get("phase")=="installed" and newer["old_dispatcher_pid"]==release["current_dispatcher_pid"]:
            details.update(scope="historical idle GMP reload",superseded_by_receipt=subsequent.name)
    if not details["latest_handoff_source_matches"]:
        return "new_handoff_awaiting_dispatcher_receipt",details
    if epoch(queue["utc"]) < int(release["utc_epoch"]) and not details["reloaded_dispatcher_observed"]:
        return "awaiting_mirror", details
    return "verified",details


def registered_installation():
    path=HERE/"historical-continuous-registered-deployment.json"
    if not path.is_file():
        return "awaiting_installation_receipt", {}
    rec=read(path)
    previous=read(HERE/"historical-continuous-gmp-deployment.json")
    release_path=HERE/"historical-cycle-registered-release.json"
    release=read(release_path)
    guest_path=HERE/"historical-registered-guest-check.json"
    guest=read(guest_path)
    fixture=read(HERE/"historical-continuous-registered-check.json")
    need(rec["phase"]=="installed" and rec["old_dispatcher_pid"]==previous["current_dispatcher_pid"]!=rec["dispatcher_pid"]
         and rec["guest_check_sha256"]==sha(guest_path) and rec["source_sha256"]==fixture["supervisor_sha256"]==
         guest["files"]["historical-continuous.py"] and rec["release_sha256"]==fixture["release_sha256"]==
         sha(release_path)==guest["files"][release_path.name] and rec["snapshot"]==release["snapshot"] and
         rec["reporter_sha256"]==release["files"]["historical-cycle-terminal-report.py"],
         "registered installation provenance does not match release or earlier dispatcher")
    continued=read(FIRST/"cpu-clock-continuation-audit.json")
    need(rec["first_supervisor_unchanged"] and rec["first_freeze_unchanged"] and rec["first_deadline_unchanged"]
         and rec["first_supervisor_pid"]==continued["new_supervisor_pid"]==guest["first_supervisor"] and
         rec["first_deadline"]==continued["deadline"] and rec["first_freeze_sha256"]==sha(FIRST/"freeze.json") and
         rec["first_active"]==guest["first_active"] and rec["new_block_count"]==0,
         "first-block scope of installation is inconsistent")
    status=read(ROLL/"status.json")
    return "verified",dict(scope="recorded installation for subsequent blocks",utc=rec["installed_utc"],
                           receipt_sha256=sha(path),source_sha256=rec["source_sha256"],
                           supersedes_source_sha256=previous["source_sha256"],dispatcher_pid=rec["dispatcher_pid"],
                           dispatcher_in_latest_mirror=status.get("pid")==rec["dispatcher_pid"],
                           first_supervisor_pid=rec["first_supervisor_pid"],first_active=rec["first_active"],
                           first_freeze_sha256=rec["first_freeze_sha256"],first_deadline=rec["first_deadline"],
                           numbered_blocks_at_installation=rec["new_block_count"])


def first_block_continuation():
    checkpoint=FIRST/"cpu-clock-checkpoint.json"
    manifest=FIRST/"cpu-clock-continuation.json"
    audit=FIRST/"cpu-clock-continuation-audit.json"
    files=[checkpoint,manifest,audit]
    received=[p.name for p in files if p.is_file()]
    if len(received)<3:
        reports=sorted((HERE/"historical-dec17-recovery-checks").glob("independent-transition-*.json"))
        if reports:
            prior=read(reports[-1])
            facts=prior["details"]
            need(prior["state"]=="verified" and facts["independently_verified_completed"]==facts["expected_completed"] and
                 facts["checkpoint_assignments"]==facts["independently_matched_assignments"],"invalid independent guest grade")
            return "verified_guest_awaiting_mirror", dict(received=received,required=len(files),
                       guest_receipt=str(reports[-1].relative_to(HERE)),guest_observed_utc=prior["observed_utc"],
                       verified_completed=facts["independently_verified_completed"],verified_assignments=facts["independently_matched_assignments"])
        return "awaiting_transition_receipts", {"received":received,"required":len(files)}
    before,change,grade=map(read,files)
    spec=read(FIRST/"freeze.json")
    release=read(HERE/"cpu-gmp-clock/release.json")
    qa=read(GMP/"fast-resume-grade.json")
    frozen_hash=sha(FIRST/"freeze.json")
    need(before["phase"]=="before" and frozen_hash==before["freeze_sha256"]==change["original_freeze_sha256"]==grade["original_freeze_sha256"],
         "continuation freeze mismatch")
    need(spec["deadline"]==before["deadline"]==change["original_deadline"]==grade["deadline"], "continuation deadline mismatch")
    need(grade["fixture_grade_sha256"]==change["fixture_grade_sha256"]==sha(GMP/"fast-resume-grade.json") and
         grade["wrapper_sha256"]==change["files"]["historical-tensor-fast-resume.py"]==qa["wrapper_sha256"] and
         change["files"]["cpu-gmp-clock/release.json"]==sha(HERE/"cpu-gmp-clock/release.json") and
         all(change["files"].get(k)==h for k,h in release["files"].items()),"continuation release mismatch")
    need(before["supervisor_pid"]==grade["old_supervisor_pid"]!=grade["new_supervisor_pid"], "unexpected continuation supervisor")
    states=Counter(r["state"] for r in before["rows"].values())
    need(set(states)<={"clear","running"} and len(before["rows"])==grade["prior_assigned_rows_retained"] and
         states["clear"]==grade["prior_completed_rows_unchanged"] and states["running"]==grade["pending_before"],
         "inconsistent pre-change aggregate")
    first_fast=set(grade["first_gmp_rows"])
    need(len(first_fast)==8 and grade["completed_gmp_rows"]>=len(first_fast),"incomplete first backend markers")
    seen=set()
    seen_fast=set()
    marker_counts=Counter()
    attempts=Counter()
    validated=0
    prev_by_kind=Counter()
    with dbread(FIRST/"trials.sqlite3") as db:
        db.execute("begin")
        need(db.execute("pragma quick_check").fetchall()==[("ok",)],"continuation copy integrity failed")
        for row in db.execute("select kind,ord,label,seed,state,started,ended,attempts,payload from trials order by kind,ord"):
            kind,ordinal,label,seed,state,start,end,tries,packed=row
            key=f"{kind}/{ordinal}"
            need(ordinal==prev_by_kind[kind],"gap in copied ordinals")
            prev_by_kind[kind]+=1
            expected_seed,arm=divmod(ordinal,len(spec["inputs"]))
            need(seed==expected_seed and label==spec["inputs"][arm]["name"],"changed frozen seed or input identity")
            previous=before["rows"].get(key)
            if previous:
                seen.add(key)
                need(label==previous["label"] and seed==previous["seed"],"checkpoint assignment mismatch")
                if previous["state"]=="clear":
                    header=json.dumps(row[:-1],separators=(",",":")).encode()
                    commitment=hashlib.sha256(len(header).to_bytes(8,"big")+header+(packed or b"")).hexdigest()
                    need(state=="clear" and previous["sha256"]==commitment, "completed logical tuple or payload changed")
                    validated+=1
                else:
                    need(tries>=previous["attempts"],"attempt count decreased")
                    attempts[(kind,tries-previous["attempts"])]+=1
            if kind=="tensor" and state in {"clear","hit"} and (not previous or previous["state"]!="clear" or key in first_fast):
                row_data=json.loads(zlib.decompress(packed))
                clock=row_data.get("cpu_clock",{})
                if clock.get("backend")=="gmp":
                    need(clock["wrapper_sha256"]==grade["wrapper_sha256"] and clock["release_sha256"]==change["files"]["cpu-gmp-clock/release.json"],
                         "production backend marker provenance mismatch")
                    marker_counts["gmp"]+=1
                    if key in first_fast:
                        seen_fast.add(key)
    status=read(FIRST/"status.json")
    need(status["deadline"]==spec["deadline"],"changed heartbeat deadline")
    details=dict(checkpoint_sha256=sha(checkpoint),continuation_manifest_sha256=sha(manifest),activation_audit_sha256=sha(audit),
                 expected_completed=states["clear"],independently_verified_completed=validated,
                 checkpoint_assignments=len(before["rows"]),independently_matched_assignments=len(seen),
                 pre_change_in_flight=states["running"],attempt_increments={f"{k}/+{i}":v for (k,i),v in sorted(attempts.items())},
                 copied_rows_per_kind=dict(prev_by_kind),copied_gmp_rows=marker_counts["gmp"],activation_gmp_rows=grade["completed_gmp_rows"],
                 audit_markers_checked=len(seen_fast),new_supervisor_in_mirrored_status=status.get("supervisor_pid")==grade["new_supervisor_pid"],
                 status_state=status["state"],workers_busy_as_of_status=status["active"],
                 status_utc=datetime.fromtimestamp(status["utc_epoch"],timezone.utc).isoformat(),
                 unchanged_deadline_utc=datetime.fromtimestamp(spec["deadline"],timezone.utc).isoformat())
    reports=sorted((HERE/"historical-dec17-recovery-checks").glob("independent-transition-*.json"))
    if reports:
        direct=read(reports[-1])["details"]
        need(all(direct[k]==details[k] for k in ("checkpoint_sha256","continuation_manifest_sha256","activation_audit_sha256")),
             "mirrored transition artifacts differ from independently checked guest files")
        details["matches_independent_guest_receipts"]=True
    complete=(len(seen)==len(before["rows"]) and validated==states["clear"] and seen_fast==first_fast)
    return ("verified" if complete else "awaiting_mirror"),details


def production_use():
    first = ROLL/"block-00001"
    if not (first/"freeze.json").is_file():
        return "awaiting_first_production_block", {}
    f = read(first/"freeze.json")
    hand = read(HERE/"historical-continuous-handoff-gmp.json")
    is_registered=f["policy"].get("comparison_backend")=="registered-polynomial-product"
    if is_registered:
        recorded=read(HERE/"historical-continuous-registered-deployment.json")
        fixture=read(HERE/"historical-continuous-registered-check.json")
        need(f.get("comparison_release_sha256")==recorded["release_sha256"]==fixture["release_sha256"] and
             f.get("comparison_sources")==fixture["frozen_sources"],"first rolling block comparison commitments differ")
        queue_sha=recorded["source_sha256"]
    else:
        queue_sha=hand["source_sha256"]
    need(f["policy"].get("cpu_clock")=="gmp" and f.get("gmp_sources")==hand["gmp_sources"] and
         f.get("queue_sha256")==queue_sha,"first rolling block release differs from isolated test")
    if not (first/"trials.sqlite3").is_file():
        return "awaiting_production_row", {"frozen_backend":"gmp"}
    with dbread(first/"trials.sqlite3") as db:
        raw=db.execute("select ord,payload from trials where kind='tensor' and state in ('clear','hit') order by ord limit 1").fetchone()
    if not raw:
        return "awaiting_production_row", {"frozen_backend":"gmp"}
    row=json.loads(zlib.decompress(raw[1]))
    need(row.get("cpu_clock",{}).get("backend")=="gmp","production row lacks expected backend")
    if is_registered:
        need("comparison_groups" in row, "registered row lacks measured groups")
    return "verified",dict(scope="first rolling production block",frozen_backend="gmp",
                           registered_comparison_policy=is_registered,row_ordinal=raw[0],
                           row_sha256=hashlib.sha256(raw[1]).hexdigest(),freeze_sha256=sha(first/"freeze.json"))


def registered_comparison():
    path=HERE/"scaled-product-registered-comparator-audit.json"
    if not path.exists():
        return "awaiting_fixture_receipt", {"expected_clocks":3,"expected_columns_per_clock":20}
    j=read(path)
    need(j["frozen_manifest_sha256"]==sha(FIRST/"freeze.json") and
         j["helper_sha256"]==sha(HERE/"scaled-product-registered-comparator.py") and
         j["audit_source_sha256"]==sha(HERE/"scaled-product-registered-comparator-audit.py"),
         "comparator regression source mismatch")
    cases=j["regressions"]["cases"]
    need(j["regressions"]["verified_cases"]==len(cases)==15 and len({c["case"] for c in cases})==15 and
         all(c["verified_whole_columns"] and c["verified_original_positions"] for c in cases),"exception branch mismatch")
    checked=set()
    with dbread(FIRST/"trials.sqlite3") as db:
        for r in j["rows"]:
            seed=r["seed"]
            need(seed in (0,1,2) and seed not in checked,"unexpected comparator row")
            original_ordinal,payload=db.execute("select ord,payload from trials where kind='tensor' and label='RSA-250' and seed=?",(seed,)).fetchone()
            original=json.loads(zlib.decompress(payload))
            columns={k:[*v[:3],v[4]] for k,v in original["tests"].items()}
            compact=json.dumps(columns,separators=(",",":")).encode()
            need(r["ordinal"]==original_ordinal and hashlib.sha256(payload).hexdigest()==r["original_payload_sha256"] and
                 r["coordinate_hash"]==original["coordinate_hash"] and r["whole_column_count"]==len(columns)==20 and
                 r["whole_columns_byte_identical"] and r["all_hits_identical"] and
                 hashlib.sha256(compact).hexdigest()==r["whole_column_sha256"], "archived comparator output mismatch")
            checked.add(seed)
    if j["complete"]:
        need(len(checked)==3 and j["total_verified_whole_columns"]==60,"unsealed comparison coverage")
    return ("verified" if j["complete"] else "in_progress_receipt"), {
        "exception_cases_checked":len(cases),"clocks_checked":len(checked),"whole_columns_checked":20*len(checked)}


def sibling_section_audit():
    path=HERE/"historical-cycle-registered-sections-audit.json"
    if not path.exists():
        return "awaiting_fixture_receipt",{}
    r=read(path)
    need(not {"historical-cycle-registered-sections.py","historical-cycle-registered-sections-audit.py"}-set(r["source_sha256"]),
         "sibling source commitments missing")
    for name in ("historical-cycle-registered-sections.py","historical-cycle-registered-sections-audit.py"):
        need(r["source_sha256"][name]==sha(HERE/name),"sibling source mismatch")
    expected={(s,b,p) for s,b in enumerate((255,2047,8191)) for p in ("equal-width","translated")}
    cases=r["regressions"]
    need(len(cases)==3 and all(c["verified_all_original_operands_and_hits"] and c["per_group_timings_undivided"] for c in cases),
         "sibling exceptional-case QA failed")
    seen=set(); columns=0
    with dbread(FIRST/"trials.sqlite3") as db:
        for v in r["rows"]:
            key=(v["seed"],v["B1"],v["profile"])
            need(key in expected and key not in seen and v["verified"] and v["original_ordered_operands_identical"]
                 and v["original_columns_and_hit_order_identical"] and v["group_time_measured_once"],
                 "sibling profile equality failed")
            seen.add(key)
            ordinal,packed=db.execute("select ord,payload from trials where kind='tensor' and label='RSA-250' and seed=?",(key[0],)).fetchone()
            original=json.loads(zlib.decompress(packed))
            need(v["original_ordinal"]==ordinal and v["original_payload_sha256"]==hashlib.sha256(packed).hexdigest() and
                 v["physical_prior_sha256"]==original["coordinate_hash"],"sibling historical source mismatch")
            ref=v["timings"]["reference"]; candidate=v["timings"]["candidate"]
            need(len(ref)==len(candidate)==r["repeats_per_variant"] and
                 ref[0]["column_operand_sha256"]==candidate[0]["column_operand_sha256"] and
                 ref[0]["prior_axes_sha256"]==candidate[0]["prior_axes_sha256"]==v["physical_prior_sha256"],
                 "sibling operand commitments differ")
            for t in candidate:
                names=[name for g in t["groups"] for name in g["columns"]]
                need(names==list(candidate[0]["column_operand_sha256"]) and len(names)==len(set(names))==v["column_count"]
                     and all(g["cpu_s"]>=0 and g["wall_s"]>=0 for g in t["groups"]) and
                     math.isclose(sum(g["cpu_s"] for g in t["groups"]),t["comparison_cpu_s"],rel_tol=1e-12,abs_tol=1e-9),
                     "joint comparison group is missing, duplicated or mischarged")
            columns+=v["column_count"]
    if r["complete"]:
        need(seen==expected,"sibling profile coverage incomplete")
    return ("verified" if r["complete"] else "in_progress_receipt"),{"profile_clocks_checked":len(seen),
             "expected":len(expected),"columns_checked":columns,"exception_controls":len(cases)}


def group_reporting_audit():
    path=HERE/"historical-cycle-registered-report-grade.json"
    if not path.exists():
        return "awaiting_fixture_receipt",{}
    r=read(path)
    flags=("ungrouped_report_equal","mixed_rows_counted_once","complete_disjoint_ordered_coverage",
           "multicolumn_groups_exactly_cover_nulls","group_cpu_and_wall_charged_once","group_only_columns_have_no_cpu_s")
    need(all(r.get(k) is True for k in flags),"grouped cost invariants failed")
    legacy=read(HERE/"historical-dec17-recovery-checks/backend-terminal-report-control.json")["source_sha256"]["historical-cycle-terminal-report.py"]
    need(r["legacy_source_sha256"]==legacy and r["generator_sha256"]==sha(HERE/"historical-cycle-registered-sections.py") and
         r["helper_sha256"]==sha(HERE/"scaled-product-registered-comparator.py"),
         "grouped reporting source commitments differ")
    need(len(r["native_rows"])==5 and all(x["all_ordered_operands_equal"] for x in r["native_rows"])
         and sum(x["columns"] for x in r["native_rows"])==100 and len(r["rejected_invalid_records"])==8,
         "grouped reporting fixture coverage incomplete")
    return "verified",{"receipt_sha256":sha(path),"grouped_report_source_sha256":r["report_source_sha256"],
                       "legacy_report_source_sha256":legacy,"native_rows":5,"native_columns":100,"malformed_cases_rejected":8}


def registered_handoff():
    release_path = HERE / "historical-cycle-registered-release.json"
    if not release_path.is_file():
        return "awaiting_grade", {}
    release = read(release_path)
    sources, validations = release["files"], release["validation"]
    need(set(sources) == {"historical-cycle-registered-sections.py", "scaled-product-registered-comparator.py",
                          "historical-cycle-sections.py", "historical-cycle-terminal-report.py"} and
         set(validations) == {"historical-cycle-registered-sections-audit.json",
                              "historical-cycle-registered-report-grade.json"}, "unexpected release roles")
    commitment = json.dumps({"files":sources, "validation":validations}, sort_keys=True, separators=(",", ":")).encode()
    identity = hashlib.sha256(commitment).hexdigest()
    need(release["snapshot"] == "registered-section-releases/" + identity, "snapshot address mismatch")
    bundle = HERE / release["snapshot"]
    need((bundle / "manifest.json").read_bytes() == release_path.read_bytes() and
         all(sha(bundle / name) == digest for name, digest in {**sources, **validations}.items()),
         "immutable source or validation bytes mismatch")
    details = dict(snapshot=release["snapshot"], release_sha256=sha(release_path),
                   source_files=len(sources), validation_files=len(validations), scope="local isolated fixture")
    path = HERE / "historical-continuous-registered-check.json"
    if not path.is_file() or not path.stat().st_size:
        return "awaiting_fixture_receipt", details
    r = read(path)
    if r["release_sha256"] != details["release_sha256"] or r["snapshot"] != release["snapshot"]:
        return "awaiting_grade", {**details, "prior_fixture_sha256":sha(path)}
    need(r["frozen_sources"] == sources and r["tested_validation"] == validations and
         r["validation_files_frozen_exactly"] and r["stale_frozen_receipt_rejected_before_scheduling"],
         "fixture release commitments disagree")
    cleared, witness = r["clear"], r["positive"]
    need(cleared["report_integrity"] == "ok" and cleared["report_counts_verified"] and
         cleared["closed_deadline_reopen_rows_identical"] and cleared["standalone_report_rows_identical"] and
         cleared["combined_unit_groups"] > 0, "fixture report or preserved ledger disagrees")
    original = "historical-cycle-sections.py"
    n = int(witness["input"])
    checks = witness["replay_checks"]
    need(witness["original_verifier"] == original and witness["original_verifier_sha256"] == sources[original] and
         witness["full_original_numerics_match"] and witness["state"] == "verified_split" and
         witness["recovery_whole_tuple_and_payload_preserved"] and witness["recovery_winner_and_original_replay_identical"]
         and checks and all(1 < int(c["divisor"]) < n and divmod(n, int(c["divisor"])) == (int(c["cofactor"]), 0)
                            for c in checks), "fixture original-witness replay disagrees")
    admission = r["admission"]
    need(admission["absent_driver"] == original and admission["absent_backend_omitted"] and
         len({case["mutation"] for case in admission["rejected_before_exposure"]}) == 7,
         "legacy fixture or release rejection coverage disagrees")
    return "verified", {**details, "grade_sha256":sha(path), "supervisor_sha256":r["supervisor_sha256"],
                        "current_supervisor_matches_fixture":sha(HERE / "historical-continuous.py") == r["supervisor_sha256"],
                        "verified_reference_divisions":len(checks), "rejected_release_mutations":7}


def resume_fixture():
    path=GMP/"fast-resume-grade.json"
    if not path.is_file():
        proc=subprocess.run(["pgrep","-f","[f]ast-resume-grade[.]py"],capture_output=True)
        running=proc.returncode==0
        return ("qa_in_progress" if running else "awaiting_fixture_receipt"), {
            "local_qa_process_observed":running,"owner_report":"positive scratch replay under validation",
            "mathematical_question":"Does a nonempty divisor list reach the same verified outcome after serialization and interruption?"}
    r=read(path)
    keys={"prior_completed","preserved_completed","freeze_sha256","initial_source_sha256","pending_ordinal",
          "frozen_worker_allocation","deadline","winner_original_replay_match"}
    if keys-set(r):
        return "awaiting_grade", {"missing_expected_fields":sorted(keys-set(r)),"receipt_sha256":sha(path)}
    need(r["prior_completed"] and r["prior_completed"]==r["preserved_completed"] and
         r["winner_original_replay_match"] is True,"stored tuple preservation or decoder replay failed")
    need(r["freeze_bytes_preserved"] is True and r["initial_state"]=="paused" and r["terminal_state"]=="verified_split"
         and r["terminal_restart_unchanged"] is True and r["frozen_worker_allocation"]=={"tensor":1}
         and r["pending_ordinal"]==1 and r["pending_identity"]=={"kind":"tensor","label":"RSA-250","seed":0}
         and (r["attempts_before"],r["attempts_after"])==(1,2) and r["final_ordinals"]==[0,1,2],
         "fixture resume identities or terminal state mismatch")
    rows=r["final_rows"]
    need([(x["ordinal"],x["matched_sections"],x["backend"]) for x in rows]==
         [(0,20,"original"),(1,20,"gmp"),(2,20,"gmp")],"fixture section provenance mismatch")
    need(r["initial_source_sha256"]==sha(HERE/"historical-tensor-ten-hour.py"),"original verifier commitment mismatch")
    old=r["committed_hit_recovery"]
    need(old["rows_byte_preserved"] and old["verified_winner_reconstructed"] and
         (old["attempts_before"],old["attempts_after"])==(1,1),"committed hit recovery failed")
    ecm=r["ecm_nonempty_hit_boundary"]
    divisor=int(ecm["verified_divisor"])
    need(ecm["same_json"] and (ecm["source_pair_type"],ecm["supervisor_pair_type"])==("tuple","list")
         and 1<divisor<int(ecm["input"]) and int(ecm["input"])%divisor==0,"fixture ECM return mismatch")
    other=r["next_block_live_positive"]
    need(other["state"]=="verified_split" and len(other["checks"])==6,"positive subsequent block failed")
    for n,checks in [(60424055579,r["winner_replay_checks"]),(int(other["n"]),other["checks"])]:
        need(checks and all(1<int(c["divisor"])<n and divmod(n,int(c["divisor"]))==(int(c["cofactor"]),0)
                            for c in checks),"positive replay division failed")
    d,x,y=map(int,r["section_witness"])
    need(math.gcd(x-y,60424055579)==d,"section witness mismatch")
    return "verified",{"scope":"bounded checkpoint fixtures","receipt_sha256":sha(path),
                       "wrapper_sha256":r["wrapper_sha256"],"checked_sections":60,"retry_attempts":[1,2],
                       "previously_completed_tuples":len(r["prior_completed"]),"committed_hit_attempts":[1,1],
                       "first_fixture_verified_divisions":len(r["winner_replay_checks"]),"subsequent_fixture_verified_divisions":6,
                       "terminal_restart_unchanged":True,"freeze_bytes_preserved":True,
                       "current_wrapper_matches_receipt":r["wrapper_sha256"]==sha(HERE/"historical-tensor-fast-resume.py")}




def torus_capacity():
    folder = HERE / "historical-torus-capacity-dec17"
    frozen = read(folder / "freeze.json")
    digest = sha(folder / "freeze.json")
    for name, expected in frozen["sources"].items():
        need(sha(folder / "src" / name) == expected, "capacity source mismatch")
    observations = []
    paths = sorted(folder.glob("row-*.json"))
    for index, path in enumerate(paths):
        row = read(path)
        job = frozen["jobs"][index]
        spec = frozen["inputs"][job["input"]]
        need(row["index"] == index and row["freeze_sha256"] == digest and row["job"] == job,
             "capacity row identity mismatch")
        result = row["result"]
        n = int(spec["n"])
        need(result["n"] == spec["n"], "capacity numerical input mismatch")
        if result["status"] == "verified split":
            d = int(result["factor"])
            need(1 < d < n and n % d == 0, "capacity divisor mismatch")
            return "candidate_readback_due", {"index": index, "factor": str(d)}
        need(result["status"] == "window cleared", "capacity row needs review")
        need(result["distinct_targets"] == job["giants"]*(2*job["baby"]+1) and
             all(math.gcd(n, int(result[k])) == 1 for k in ("order_residue", "target_residue")),
             "capacity window certificate mismatch")
        for key, expected in job.get("baseline_residues", {}).items():
            need(result[key] == expected, "capacity baseline residue mismatch")
        observations.append({"index": index, "name": spec["name"], "targets": result["distinct_targets"],
                             "cpu_seconds": row["whole_cpu_seconds"], "peak_rss_kib": row["max_rss_kib"]})
    return ("verified" if len(paths) == len(frozen["jobs"]) else "in_progress_receipt"), {
        "complete_rows": len(paths), "scheduled_rows": len(frozen["jobs"]), "observations": observations,
        "next_index": len(paths) if len(paths) < len(frozen["jobs"]) else None,
        "liveness": "Local receipt validation only; owner must refresh the remote progress observation."}


def ecm50_cost():
    manifest = read(HERE / "historical-ecm50-cost-pilot-manifest.json")
    need(sha(HERE / "historical-ecm50-cost-pilot.py") == manifest["driver_sha256"], "ECM pilot source mismatch")
    n = int(manifest["input"]["n"])
    folder = HERE / "historical-ecm50-cost-pilot"
    complete = []
    for index in range(8):
        paths = sorted(folder.glob(f"row-{index:02d}-attempt-*.json"))
        if not paths:
            continue
        row = read(paths[-1])
        need(row["index"] == index and row["sigma"] == manifest["sigmas"][index] and
             row["input_sha256"] == manifest["input"]["sha256"] and
             row["driver_sha256"] == manifest["driver_sha256"], "ECM pilot row identity mismatch")
        for value in row.get("proper_divisors", []):
            d = int(value)
            need(1 < d < n and n % d == 0, "ECM pilot divisor mismatch")
        if row["status"] == "hit":
            return "candidate_readback_due", {"index": index, "divisors": row["proper_divisors"]}
        need(row["status"] in {"clear", "running", "interrupted"}, "ECM pilot error needs review")
        if row["status"] == "clear":
            complete.append({"index": index, "cpu_seconds": row["parent_plus_child_cpu_seconds"],
                             "peak_rss_kib": row["child_peak_rss_kib"]})
    return ("verified" if len(complete) == 8 else "in_progress_receipt"), {
        "completed_rows": len(complete), "scheduled_rows": 8, "observations": complete,
        "next_action": "Refresh completed rows and sanitized verbose logs; check proper divisors independently."}


def kummer_clock_pair():
    ledger = HERE / "historical-kummer-clock-repeat-262144.jsonl"
    manifest = {r["label"]: r["n"] for r in
                map(json.loads,(HERE/"torsor-four-slot-inputs.jsonl").read_text().splitlines())}
    expected = [(label,bound) for label in ("row08","hard-2") for bound in (65536,262144)]
    lines = ledger.read_bytes().splitlines(keepends=True) if ledger.is_file() else []
    partial = bool(lines and not lines[-1].endswith(b"\n"))
    if partial:
        lines.pop()
    need(len(lines)<=len(expected),"extra clock comparison row")
    anchors = {}
    observations = []
    for line,(label,bound) in zip(lines,expected):
        r = json.loads(line)
        n = int(manifest[label])
        need(r["manifest_label"]==label and r["n"]==manifest[label] and
             (r["bound"],r["width"])==(bound,8192),"clock comparison input mismatch")
        need(r["public_worker_sha256"]=="79d3bc7831507ac4b6f14fb14f034d823fd0306236cd3158813994d0faabdb5e",
             "clock comparison worker mismatch")
        need(0<=r["seed_index"]<32 and math.isfinite(r["cpu_seconds"]) and r["cpu_seconds"]>=0,
             "invalid clock comparison seed or timing")
        target = r.get("target_x")
        if target is not None:
            need(0<=int(target)<n,"target outside public modulus")
        seed,prior = anchors.get(label,(r["seed_index"],target))
        need(seed==r["seed_index"] and (target is None or prior is None or prior==target),
             "paired clock rows have different origins")
        anchors[label] = seed,target if target is not None else prior
        if r["status"]=="verified split":
            factor = int(r["factor"])
            need(1<factor<n and n%factor==0,"clock comparison divisor mismatch")
            return "candidate_readback_due",{"label":label,"factor":str(factor),"row_sha256":hashlib.sha256(line).hexdigest()}
        if r["status"]!="window cleared":
            return "review",{"label":label,"observed_status":r["status"]}
        need(target is not None and r["distinct_positive_exponents"]==2*8192*8193 and
             all(math.gcd(n,int(r[k]))==1 for k in ("ordinary_residue","target_residue")),
             "incomplete cleared window")
        observations.append({"label":label,"bound":bound,"cpu_seconds":r["cpu_seconds"]})
    state = "verified" if len(lines)==4 and not partial else "in_progress_receipt"
    return state,{"complete_rows":len(lines),"partial_tail":partial,"observations":observations,
                  "next_pair":expected[len(lines)] if len(lines)<4 else None}


def kummer_two_windows():
    manifest = {row["label"]: int(row["n"]) for row in
                map(json.loads,(HERE/"torsor-four-slot-inputs.jsonl").read_text().splitlines())}
    specs = (("timing",1024,16384,("matched-hard-0","hard-0")),
             ("rsa100",8192,262144,("row03",)))
    observed = []
    pending = []
    for suffix,width,bound,labels in specs:
        path = HERE/f"historical-kummer-paired-twist-{suffix}.jsonl"
        lines = path.read_bytes().splitlines(keepends=True) if path.exists() else []
        complete = [json.loads(line) for line in lines if line.endswith(b"\n")]
        if not complete:
            pending.extend(labels)
            continue
        header,*rows = complete
        need(header["kind"]=="protocol" and (header["width"],header["bound"])==(width,bound)
             and len(rows)<=len(labels),"paired window settings")
        sources = header["sources_sha256"]
        need(sources.get("historical-kummer-fresh-target.py")==
             "79d3bc7831507ac4b6f14fb14f034d823fd0306236cd3158813994d0faabdb5e",
             "paired window worker")
        for name,digest in sources.items():
            need(Path(name).name==name and sha(HERE/name)==digest,"paired window source")
        if suffix=="timing":
            need(sha(HERE/"historical-kummer-paired-twist-timing.py")==header["wrapper_sha256"],
                 "paired window sampler")
        for label,row in zip(labels,rows):
            n = manifest[label]
            need(row["label"]==label and int(row["n"])==n,"paired window modulus")
            if "factor" in row:
                factor = int(row["factor"])
                need(1<factor<n and n%factor==0,"paired window divisor")
                return "candidate_readback_due",dict(label=label,factor=str(factor))
            x = int(row["target_x"])
            twist = row["twist"]
            u,d = int(twist["base_x"]),int(twist["d"])
            a,b = int(row["E"]["a"]),int(row["E"]["b"])
            need(d==(u**3+a*u+b)%n and math.gcd(d,n)==1 and twist["jacobi"]==-1 and
                 int(twist["target_x"])==d*x%n,"paired window common target")
            for k,target in (("original_window",x),("twist_window",d*x%n)):
                w = row[k]
                need(w["n"]==row["n"] and w["seed_index"]==row["seed_index"] and
                     w["status"]=="window cleared" and int(w["target_x"])==target and
                     (w["width"],w["bound"])==(width,bound) and
                     w["distinct_positive_exponents"]==2*width*(width+1) and
                     all(math.gcd(n,int(w[key]))==1 for key in ("ordinary_residue","target_residue")),
                     "paired window residue or settings")
            old,both = row["original_total_cpu"],row["augmented_total_cpu"]
            need(0<old<=both and math.isfinite(both),"paired window timing")
            observed.append(dict(label=label,width=width,bound=bound,old_cpu=old,both_cpu=both))
        pending.extend(labels[len(rows):])
        if len(lines)>len(complete) and len(rows)==len(labels):
            return "review",dict(reason="partial trailing row",ledger=path.name)
    return ("in_progress_receipt" if pending else "verified"),dict(observed=observed,pending=pending)


def paired_torsor_rigidity():
    path = HERE/"linked-torsor-paired-slope-rigidity.jsonl"
    digest = "0cb261d40db51f23d83ad8b774f8a95db18487416b408169a3a93ae6205421d9"
    labels = ["matched-hard-0","hard-0"]
    manifest = {r["label"]:r["n"] for r in
                map(json.loads,(HERE/"torsor-four-slot-inputs.jsonl").read_text().splitlines())}
    data = path.read_bytes() if path.is_file() else b""
    lines = data.splitlines(keepends=True)
    partial = bool(lines and not lines[-1].endswith(b"\n"))
    rows = [json.loads(line) for line in (lines[:-1] if partial else lines)]
    need(len(lines)<=5,"extra paired torsor record")
    if rows:
        h = rows[0]
        need(h["kind"]=="protocol" and h["labels"]==labels and h["K"]==64 and
             h["curve_seed"]=="matched-torsor-ten-hour-dec17-v1-0" and
             int(h["clock"])==math.lcm(*range(1,256,2))<<16,"paired torsor settings")
        for name,value in h["source_sha256"].items():
            need(Path(name).name==name and sha(HERE/name)==value,"paired torsor source digest")
    observed = []
    for i,label in enumerate(labels):
        start = 1+2*i
        if len(rows)<=start:
            break
        sample = rows[start]
        n = int(manifest[label])
        need((sample["kind"],sample["label"],sample["n"])==("slopes",label,manifest[label]) and
             len(sample["t"])==64 and all(0<=int(t)<n for t in sample["t"]),"paired torsor slope draw")
        if len(rows)==start+1:
            break
        r = rows[start+1]
        need((r["kind"],r["label"],r["n"])==("result",label,manifest[label]) and
             r["guards"]==[] and r["exact_splits"]==[] and len(r["records"])==64,"paired torsor result or guards")
        marks = r["records"]
        for t,legs in zip(sample["t"],marks):
            need(len(legs)==2 and all(int(leg["slope"])==(int(t)+k)%n for k,leg in enumerate(legs)),
                 "paired torsor slope correspondence")
        A,C = (int(r["model"][k]) for k in ("A","C"))
        need(set(r["arms"])=={"paired","cyclic"},"paired torsor arms")
        for offset,name in enumerate(("paired","cyclic")):
            a = r["arms"][name]
            coeff = a["quadratic_coefficients_constant_then_linear"]
            need(a["right_record_offset"]==offset and len(coeff)==a["eligible_quadratics"]==a["distinct_quadratics"]==64 and
                 a["distinct_record_pairs"]==a["unit_pairs"]==2016 and not a["nonunits"] and
                 int(a["gcd"])==math.gcd(int(a["product"]),n)==1,"paired torsor resultant counts or gcd")
            for k,(index,constant,linear) in enumerate(coeff):
                x,z = int(marks[k][0]["unscaled_x"]),int(marks[(k+offset)%64][1]["unscaled_x"])
                den = (x-z)**2
                c,b = int(constant),int(linear)
                need(index==k and math.gcd(den*(b*b-4*c),n)==1 and
                     (den*c-(x*z-C)**2)%n==0 and (den*b+2*((x+z)*(x*z+C)+2*A*x*z))%n==0,
                     "paired torsor signed quadratic")
        observed.append(dict(label=label,regular_quadratics_per_arm=64,unit_pairs_per_arm=2016,guards=0))
    closed = len(observed)==len(labels)
    receipt_sha = hashlib.sha256(data).hexdigest()
    if closed:
        need(not partial and receipt_sha==digest,"paired torsor sealed digest")
    return ("verified" if closed else "in_progress_receipt"),dict(
        observed=observed,pending=labels[len(observed):],partial_tail=partial,complete_lines=len(rows),sha256=receipt_sha)


def gaussian_two_role_check():
    base = "gaussian-two-role-"
    pins = {
        "public.json": "7309c2ffd85dc58675eefced058c6011ba2c711fc0005066f55cbc93a923944a",
        "seal.json": "1ffbaea53c7a77821cb9a985f445f74d328a7ca7b18c145c3a4fec7888aaef12",
        "search.jsonl": "c0d284cdcb52bb361c937cf59838564f5a35aac6790228cd430eb5ac54a78ca3",
        "public-repeat.jsonl": "f1334fcf934094056a5187f252b52573088eb7257ee70f63285dd9d941c5730d",
        "search.py": "d3ddd77c5966769c60706b26bf617aa78eba18b35894096b12cebe0b5d1407f1",
        "grade.py": "613ac524cf0cbc01ae07e489e9461fa0e2b24ff67dee4bbd37df8aeb5d27e8c5",
    }
    required = ("public.json","seal.json","freeze.json")
    missing = [base+key for key in required if not (HERE/(base+key)).is_file()]
    if missing:
        return dict(awaiting=missing)
    for filename in ("public.json","seal.json","search.py","grade.py"):
        need(sha(HERE/(base+filename)) == pins[filename], "two-role file differs: "+filename)
    seal = read(HERE/(base+"seal.json"))
    freeze = read(HERE/(base+"freeze.json"))
    controls = read(HERE/(base+"public.json"))
    clock = math.lcm(*range(1,1025))
    need(seal["public_manifest"] == base+"public.json" and seal["public_sha256"] == pins["public.json"]
         and seal["freeze_sha256"] == sha(HERE/(base+"freeze.json")) and seal["distinct_primes"] == 4
         and freeze["source_sha256"] == sha(HERE/(base+"generate.py"))
         and freeze["helper_sha256"] == sha(HERE/"gaussian-residual-pair-controls-generate.py")
         and int(freeze["clock_decimal"]) == clock and [r["id"] for r in controls] == freeze["labels"] == ["GTR01","GTR02"],
         "two-role generation seal or clock")
    moduli = {r["id"]:int(r["n"]) for r in controls}
    need(math.gcd(moduli["GTR01"],moduli["GTR02"]) == 1, "two-role controls share a prime")
    repeated = ("hard-1","row24")
    for r in map(json.loads,(HERE/"torsor-four-slot-inputs.jsonl").read_text().splitlines()):
        if r["label"] in repeated:
            moduli[r["label"]] = int(r["n"])
    audit = HERE/"gaussian-residual-pair-wheel-audit.py"
    need(sha(audit) == "3e1a327bdf21f32ac6229f75e6af054b888f0e667db2be42f4b244672ad6edf2","two-role ladder source")
    ladder = runpy.run_path(str(audit))["ladder"]
    trace = runpy.run_path(str(HERE/(base+"grade.py")))["trace"]
    verified, ledgers, pending = {}, {}, []
    for name,labels,manifest in (
        ("search.jsonl",tuple(freeze["labels"]),pins["public.json"]),
        ("public-repeat.jsonl",repeated,"8ddea8fca9d623c58a739cd95382469959c9d7c31982f6e38974d7679aedcd29"),
    ):
        path = HERE/(base+name)
        data = path.read_bytes() if path.is_file() else b""
        lines = data.splitlines(keepends=True)
        tail = bool(lines and not lines[-1].endswith(b"\n"))
        need(len(lines) <= 3, "extra two-role row: "+name)
        rows = [json.loads(line) for line in (lines[:-1] if tail else lines)]
        if rows:
            head = rows.pop(0)
            need(head["clock_bits"] == clock.bit_length() and head["width"] == 64
                 and head["public_sha256"] == manifest and head["solver_sha256"] == pins["search.py"], "two-role ledger header")
        ledgers[name] = dict(complete_rows=len(rows),partial_tail=tail,next_input=next(iter(labels[len(rows):]),None))
        for label,r in zip(labels,rows):
            n = moduli[label]
            x = int(r["normalized_x"])
            wheel = r["torus_wheel"]
            need(r["id"] == label and int(r["n"]) == n and 0 <= x < n and math.isfinite(r["cpu"])
                 and 0 < r["acquisition_cpu"] <= r["bulk_cpu"] <= r["cpu"] and 0 < wheel["cpu"] < math.inf,
                 "two-role input, projection or CPU")
            if name == "public-repeat.jsonl":
                need(int(r["aggregate_gcd"]) == 1 and not r["cells"] and not r["norm_checks"]
                     and "factor" not in wheel, "two-role public repeat outcome")
                continue
            # Re-evaluate the contracted origin and the recorded cell on the public modulus.
            u,v = ladder(5*pow(4,-1,n)%n,clock,n)
            need(math.gcd(v,n)==1 and (v*x-u)%n==0, "two-role projected origin")
            u,v = ladder(x,4093,n)
            norm = dict(norm=4093,prime=True,denominator_gcd=str(n),numerator_gcd="1")
            need(r["norm_checks"] == [norm] and math.gcd(v,n)==n and math.gcd(u,n)==1,
                 "two-role order 4093 at both primes")
            need(len(r["cells"]) == 1, "two-role proper cells")
            for i,j,div,other in r["cells"]:
                g,h = int(div),int(other)
                need(1 <= i <= j <= 64 and i*i+j*j==4093 and 1<g<n and g*h==n and int(r["aggregate_gcd"])==g,
                     "two-role exact division or cell label")
                a,b = ladder(x,i,n)
                c,d = ladder(x,j,n)
                need(math.gcd(b*d,n) == 1 and math.gcd(a*d+b*c,n) == g, "two-role numerical cell witness")
                need((wheel["trace"],wheel["stage"],wheel["j"],wheel["a"]) == (3,2,19,103)
                     and int(wheel["factor"])==h, "two-role complementary Williams divisor")
                t = trace(clock,3,n)
                need(math.gcd(trace(210*wheel["j"],t,n)-trace(wheel["a"],t,n),n)==h,
                     "two-role Williams trace witness")
                verified[label] = dict(cell=[i,j],section_divisor=div,williams_divisor=other,order_at_both_primes=4093,
                                       denominator_gcd=str(n),numerator_gcd="1")
        if len(rows) < len(labels):
            pending.append(base+name)
        else:
            need(hashlib.sha256(data).hexdigest() == pins[name], "two-role sealed ledger: "+name)
    return dict(ledgers=ledgers,verified=verified,distinct_verified_moduli=len(verified),expected_sha256=pins,awaiting=pending)


def gaussian_rank_control():
    base = "gaussian-two-rank-"
    specs = {
        base+"search.jsonl": (1,"161f5044325edb0ee9727bee0e43706b9cb8128c5e982e36337505889077ffee"),
        base+"raw.jsonl": (16,"8dd767c6848a03a29ddf43a958415fff06b38c815f4322cdb3903e93a0c2288d"),
        "gaussian-two-role-baselines.jsonl": (3,"85501363ad475c4cc22a5fd60781136b60eb078adc0465c1c15bc2b92a48e997"),
    }
    required = [HERE/(base+k) for k in ("public.json","seal.json","freeze.json")]
    missing = [p.name for p in required if not p.is_file()]
    if missing:
        return dict(awaiting=missing)
    public_path,seal_path,freeze_path = required
    seal = read(seal_path)
    need(sha(seal_path)=="8a527f756c23e0803d3cd5698c23a9e9b063902228446d56e78ee59c549cf3a1"
         and seal["public_sha256"]==sha(public_path) and seal["rule_sha256"]==sha(freeze_path)
         and seal["verified_ecpp"]==2, "GRK01 generation seal")
    public = read(public_path)
    need([r["id"] for r in public]==["GRK01"], "GRK01 public modulus")
    n = int(public[0]["n"])
    report = dict(awaiting=[],ledgers={},proper_slots=[],strict_slots=[])
    audit = HERE/"gaussian-residual-pair-wheel-audit.py"
    need(sha(audit)=="3e1a327bdf21f32ac6229f75e6af054b888f0e667db2be42f4b244672ad6edf2","GRK01 ladder source")
    ladder = runpy.run_path(str(audit))["ladder"]
    abscissas = []

    def cell(x,i,j,g,h):
        need((i,j)==(27,58) and 1<g<n and g*h==n, "GRK01 recorded cell or cofactor")
        a,b = ladder(x,i,n)
        c,d = ladder(x,j,n)
        need(math.gcd(b*d,n)==1 and math.gcd(a*d+b*c,n)==g, "GRK01 recorded cell arithmetic")

    for filename,(count,digest) in specs.items():
        path = HERE/filename
        data = path.read_bytes() if path.is_file() else b""
        lines = data.splitlines(keepends=True)
        partial = bool(lines and not lines[-1].endswith(b"\n"))
        need(len(lines)<=count+1, "extra row in "+filename)
        records = [json.loads(line) for line in (lines[:-1] if partial else lines)]
        header = records.pop(0) if records else None
        report["ledgers"][filename] = dict(complete_rows=len(records),partial_tail=partial,terminal_sha256=digest)
        if len(records)==count:
            need(hashlib.sha256(data).hexdigest()==digest, "GRK01 terminal digest: "+filename)
        else:
            report["awaiting"].append(filename)
        if header is None:
            continue
        if filename==base+"search.jsonl":
            need(header["public_sha256"]==seal["public_sha256"] and header["width"]==64
                 and header["solver_sha256"]==sha(HERE/"gaussian-two-role-search.py"), "GRK01 fixed header")
            for r in records:
                need(r["id"]=="GRK01" and int(r["n"])==n and len(r["cells"])==1, "GRK01 fixed input")
                i,j,g,h = map(int,r["cells"][0])
                x = int(r["normalized_x"])
                cell(x,i,j,g,h)
                a,b = ladder(x,4093,n)
                need(int(r["aggregate_gcd"])==g and math.gcd(a,n)==1 and math.gcd(b,n)==n
                     and r["norm_checks"]==[dict(norm=4093,prime=True,numerator_gcd="1",denominator_gcd=str(n))],
                     "GRK01 fixed order at both primes")
                need(set(r["torus_wheel"])=={"cpu"} and r["torus_wheel"]["cpu"]>0, "GRK01 Williams clearance")
                report.update(fixed_cell=[i,j],divisor=str(g),cofactor=str(h),order_at_both_primes=4093,williams_cleared=True)
        elif filename==base+"raw.jsonl":
            need(header["public_sha256"]==seal["public_sha256"] and header["source_sha256"]==sha(HERE/(base+"raw.py"))
                 and header["slots"]==16, "GRK01 raw header")
            for index,r in enumerate(records):
                need(r["slot"]==index and 0<=int(r["raw"])<n and 0<=int(r["x_e"])<n
                     and r["screened_off_diagonal_cells"]==2016 and not r["whole"], "GRK01 raw slot")
                abscissas.append(int(r["raw"]))
                x = int(r["x_e"])
                a,b = ladder(x,4093,n)
                den = math.gcd(b,n)
                need(int(r["scalar_4093_numerator_gcd"])==math.gcd(a,n)==1
                     and int(r["scalar_4093_denominator_gcd"])==den, "GRK01 raw annihilation")
                for hit in r["proper"]:
                    need(hit["phase"]=="off-diagonal" and int(hit["gcd"])==int(hit["divisor"]) and hit["norm"]==4093,
                         "GRK01 raw event")
                    cell(x,hit["u"],hit["v"],int(hit["divisor"]),int(hit["cofactor"]))
                if r["proper"]:
                    report["proper_slots"].append(index)
                    if den==n:
                        report["strict_slots"].append(index)
        else:
            need(header["solver_sha256"]==sha(HERE/"gaussian-two-role-baselines.py"),"GRK01 baseline source")
            for name,r in zip(("GTR01","GTR02","GRK01"),records):
                need(r["id"]==name, "GRK01 baseline row order")
                if name=="GRK01":
                    need(int(r["n"])==n and r["public_sha256"]==seal["public_sha256"] and not r["verified_splits"]
                         and [v["base"] for v in r["pollard"]]==list(range(2,10))
                         and [v["curve_index"] for v in r["elliptic"]]==[0,1], "GRK01 baseline arms")
                    for arm in r["pollard"]+r["elliptic"]:
                        need(not arm["proper"] and not arm["whole"] and arm["wheel_rows"]==len(arm["row_products"])==32
                             and arm["wheel_cells"]==768 and all(math.gcd(int(v),n)==1 for v in arm["row_products"]),
                             "GRK01 baseline product clearance")
                    report["cleared_baselines"] = dict(pollard_bases=8,elliptic_curves=2)
    grade_path = HERE/(base+"grade.json")
    if not grade_path.is_file():
        report["awaiting"].append(grade_path.name)
    else:
        grade = read(grade_path)
        need(sha(grade_path)=="b4f568f9c0fb8be9ebf4a4bbf47c339c0e25b5daaf467b1fd511c3e30c9fde9c"
             and int(grade["n"])==n and grade["search_sha256"]==specs[base+"search.jsonl"][1]
             and [r["order"] for r in grade["roles"]]==[4093,4093], "GRK01 independent grade")
        primes = [int(r["prime"]) for r in grade["roles"]]
        need(primes[0]!=primes[1] and math.prod(primes)==n,"GRK01 grading factors")
        if base+"raw.jsonl" not in report["awaiting"]:
            strict = report["strict_slots"]
            square = [i for i in strict if all(pow(abscissas[i]**3-abscissas[i],(p-1)//2,p)==1 for p in primes)]
            need(grade["raw_proper"]==len(report["proper_slots"])==8 and grade["both_order_slots"]==strict==[2,6,7]
                 and grade["original_curve_on_both_primes"]==square==strict, "GRK01 strict slots and square classes")
            report["original_curve_on_both_primes"] = square
    return report


def gaussian_residual_pair():
    prefix = "gaussian-residual-pair-"
    labels = ("G01", "G02", "G03", "G04", "hard-0", "row03")
    pins = {
        "controls-seal.json": "af217c18af7b8dc86310587a211e732c9c30f9c2b4a2da52a5c0c7c309062eec",
        "menu.json": "372fa30af374473e9458cbd2dcc53b6ae5e4d43f5f570b58f5bce34f59f882f1",
        "search.jsonl": "e85922fa4ab580014724e906c3cf04e1298b7f97ac5fc5f77a8c603c730dda0c",
        "wheel.jsonl": "65a132cedea9dfbd551b936c4b9ab9f72aa6d944dcbb7ddffda0f4849dca7b29",
        "wheel-audit.json": "aaf54cf00ee2a58bcd05171b5c289bb3fbd37dbd820914a07cd07496a401755e",
        "comparison-public.json": "75439d590a2806f0ef732a00cf343c77b92439b0ce449f389bd5d5ff61765b55",
        "comparison-grade.json": "5e39ab9e6bd3b8b779483f66c1287ea1ce5ad02c6b50b5c73c4cb13400c32f16",
        "rational-gcd.jsonl": "db61bc04b26903d623ea6e4781c13ee844ea7ca43acfb20aec47653d34b85137",
    }
    files = {key: HERE / (prefix + key) for key in pins}
    missing = [key for key,p in files.items() if not p.is_file()]
    for key in ("controls-seal.json", "menu.json"):
        if key in missing:
            return "awaiting_manifest", dict(missing=missing)
    sources = {}

    def check_source(name, digest):
        need(sha(HERE/name) == digest, "Gaussian source differs: " + name)
        sources[name] = digest

    def checked_json(key):
        need(sha(files[key]) == pins[key], "Gaussian receipt differs: " + key)
        return read(files[key])

    seal = checked_json("controls-seal.json")
    menu = checked_json("menu.json")
    check_source(prefix+"controls-freeze.json", seal["freeze_sha256"])
    check_source(prefix+"controls-public.json", seal["public_sha256"])
    check_source(prefix+"menu.py", menu["source_sha256"])
    check_source(prefix+"wheel-audit.py", "3e1a327bdf21f32ac6229f75e6af054b888f0e667db2be42f4b244672ad6edf2")
    check_source(prefix+"comparison.py", "cd8412cf50b96bc11e20cacd81ee05939a034d485e072735b260def52a868051")
    generated = read(HERE/(prefix+"controls-public.json"))
    need(menu["control_sha256"] == seal["public_sha256"] and list(labels) == [r["id"] for r in menu["rows"]]
         and generated == [{k:r[k] for k in ("id","n")} for r in menu["rows"][:4]], "Gaussian menu inputs")
    progress, splits, contracted, pending = {}, {}, {}, list(missing)
    solver_sources = {"search":"ebd1836702d611895a791ed14c1b841af4331843d9852a250fac6b9db7dd3b2f",
                      "wheel":"58c3f61b475773bda7e9c96678677dce071856e6bf245d36c089cfa28beab21c",
                      "rational-gcd":"bd6cd9b136dcfaa23da5b930c81b4c8a4a92181f3943651758ca2ea77bd954a7"}

    for arm in ("search", "wheel", "rational-gcd"):
        check_source(prefix+arm+".py", solver_sources[arm])
        key = arm + ".jsonl"
        expected = labels[:4] if arm == "rational-gcd" else labels
        data = files[key].read_bytes() if key not in missing else b""
        lines = data.splitlines(keepends=True)
        tail = bool(lines and not lines[-1].endswith(b"\n"))
        if tail:
            lines.pop()
        need(len(lines)+int(tail) <= len(expected)+1, "extra Gaussian ledger row: " + arm)
        rows = list(map(json.loads, lines))
        if rows:
            head = rows.pop(0)
            need(head["menu_sha256"] == pins["menu.json"], "Gaussian ledger menu: " + arm)
            need(head["source_sha256" if arm == "rational-gcd" else "solver_sha256"] == solver_sources[arm],
                 "Gaussian ledger source: " + arm)
            if arm == "wheel":
                check_source("held-kummer-additive-shear-two-shifts-complete.py", head["group_sha256"])
        progress[arm] = dict(complete_rows=len(rows), partial_tail=tail, next_input=next(iter(expected[len(rows):]),None))
        if len(rows) < len(expected):
            pending.append(key)
        else:
            need(hashlib.sha256(data).hexdigest() == pins[key], "Gaussian sealed ledger: " + arm)
        for target,r in zip(menu["rows"],rows):
            uid,n = target["id"],int(target["n"])
            need(uid == r["id"], "Gaussian row order")
            if arm == "rational-gcd":
                need(not r["fixed"] and not r["torus"] and r["raw"] == [[], []], "Gaussian rational comparison")
                continue
            need(int(r["n"]) == n and len(r["banks"]) == len(target["banks"]) == 2, "Gaussian row or bank count")
            measured = set()
            points = []
            for bank,draw in zip(r["banks"],target["banks"]):
                for side in ("left","right"):
                    marks = bank[side]
                    need(len(marks) == 16 and [m["raw"] for m in marks] == draw[side], "Gaussian frozen abscissas")
                    points.extend(m["x_e"] for m in marks)
                    for mark in marks:
                        if arm == "wheel":
                            for hit in mark["proper"]:
                                g = int(hit["divisor"])
                                need(1 < g < n and g*int(hit["cofactor"]) == n, "Gaussian wheel exact division")
                                measured.add(g)
                                for _,v in hit.get("signed_orders",[]):
                                    need(1 < int(v) <= n and n % int(v) == 0, "Gaussian signed wheel witness")
                        else:
                            if "guard" in mark:
                                measured.add(int(mark["guard"][-1]))
                            measured.update(int(v) for _,v in mark["one_point"])
                if arm == "search":
                    for cell in bank["mixed"]:
                        need(0 <= cell["i"] < 16 and 0 <= cell["j"] < 16, "Gaussian mixed pair")
                        for i,j,v in cell["hits"]:
                            need(1 <= i < 32 and 1 <= j < 32, "Gaussian mixed indices")
                            measured.add(int(v))
            if uid in contracted:
                need(contracted[uid] == points, "Gaussian contracted abscissas differ")
            contracted[uid] = points
            need(all(1 < g <= n and n % g == 0 for g in measured), "Gaussian witness is not a divisor")
            proper = sorted(g for g in measured if g<n)
            reported = r["factors" if arm == "search" else "verified_splits"]
            need(reported == [[str(g),str(n//g)] for g in proper], "Gaussian factor list or exact cofactor")
            if proper:
                splits.setdefault(arm, {})[uid] = list(map(str,proper))

    if "comparison-public.json" not in missing:
        prep = checked_json("comparison-public.json")
        check_source(prefix+"comparison-protocol.md",prep["protocol_sha256"])
        need(prep["menu_sha256"] == pins["menu.json"] and [r["id"] for r in prep["rows"]] == list(labels[:4]),
             "Gaussian public comparison inputs")
    if "comparison-grade.json" not in missing:
        grade = checked_json("comparison-grade.json")
        need(grade["menu_sha256"] == pins["menu.json"] and grade["elliptic_sha256"] == pins["search.jsonl"]
             and grade["preparation_sha256"] == pins["comparison-public.json"] and len(grade["rows"]) == 4,
             "Gaussian postgrade commitments")
        for target,r in zip(generated,grade["rows"]):
            p,q = map(int,r["known_factors"])
            need(target["id"] == r["id"] and 1 < p < int(target["n"]) and 1 < q and p*q == int(target["n"]),
                 "Gaussian supplied grading factors")
            need({name:a["mixed_pairs_graded"] for name,a in r["arms"].items()} ==
                 {"fixed_rational":1,"raw_x_rational":512,"torus":1,"single_elliptic":0},
                 "Gaussian comparator coverage")
    if "wheel-audit.json" not in missing:
        audit = checked_json("wheel-audit.json")
        need(audit["source_sha256"] == {prefix+k:pins[k] for k in ("menu.json","search.jsonl","wheel.jsonl")}
             and [r["id"] for r in audit["rows"]] == list(labels), "Gaussian post-seal wheel audit")
    details = dict(ledgers=progress, split_witnesses_by_method=splits, source_sha256=sources,
                   expected_terminal_sha256=pins, awaiting=sorted(set(pending)))
    stages = ("controls-seal.json","menu.json","comparison-public.json","search.jsonl","comparison-grade.json",
              "wheel.jsonl","wheel-audit.json")
    times = [files[key].stat().st_mtime_ns for key in stages if key not in missing]
    details["chronology"] = dict(receipts=stages, local_mtimes_in_order=times == sorted(times),
                                 wheel_role="Subsequent single-point comparator on the original frozen menu.")
    if not pending:
        need(splits.get("wheel") == splits.get("search") and set(splits.get("search",{})) == {"G02","G04"}
             and math.gcd(int(generated[1]["n"]),int(generated[3]["n"])) == 1, "Gaussian independent split controls")
        details["distinct_verified_moduli"] = 2
    two_role = gaussian_two_role_check()
    details["matched_order_controls"] = two_role
    rank = gaussian_rank_control()
    details["GRK01"] = rank
    details["awaiting"] = sorted(set(pending + two_role["awaiting"] + rank["awaiting"]))
    if details["awaiting"]:
        return "in_progress_receipt", details
    return "verified", details


def powered_torus_width():
    generated = HERE.parents[1]/"cubic-reproducibility-audit/kummer-section-ranks/slice-propagation/coherent-powers"
    manifest = dict(line.split("\t") for line in (generated/"moduli.tsv").read_text().splitlines()[1:])
    manifest.update({r["label"]:r["n"] for r in
                     map(json.loads,(HERE/"torsor-four-slot-inputs.jsonl").read_text().splitlines())})
    seeds = {"family-512":[0,1,2],"ordinary-512":[0,1,2],"row03":[0],"hard-0":[0]}
    schedule = [(label,s) for label,bank in seeds.items() for s in bank]
    widths = [2,4,8,16,32]
    key = next(r for r in read(generated/"answer-key.json") if r["id"]=="family-512")
    factors = {int(key["p"]),int(key["q"])}
    need(len(factors)==2 and all(f.bit_length()==512 for f in factors) and
         math.prod(factors)==int(manifest["family-512"]),"powered torus generated factor key")

    path = HERE/"held-powered-torus-width.jsonl"
    data = path.read_bytes() if path.is_file() else b""
    lines = data.splitlines(keepends=True)
    partial = bool(lines and not lines[-1].endswith(b"\n"))
    need(len(lines)<=1+len(schedule),"extra powered torus width row")
    rows = [json.loads(line) for line in (lines[:-1] if partial else lines)]
    if rows:
        h = rows.pop(0)
        need(h["seeds"]==seeds and h["widths"]==widths and h["protocol"]=="two fixed prefixes, powered by 210^90"
             and h["source_sha256"]==sha(HERE/"held-powered-torus-width.py")==
             "2ee9dc1ef8533fcf23c8ea3b5d25d8bc7ab4c1a7a5aefa1162adc52b768a98bf","powered torus width protocol")
    split_seeds = []
    witnesses = 0
    for r,(label,seed) in zip(rows,schedule):
        n = int(manifest[label])
        need((r["id"],r["seed"],r["n"])==(label,seed,manifest[label]) and
             [c["width"] for c in r["checks"]]==widths,"powered torus width input or schedule")
        for c in r["checks"]:
            hit = label=="family-512" and c["width"]==32
            need(not c["axes"] and not c["whole"] and len(c["proper"])==(2 if hit else 0),
                 "powered torus width leaves")
            g = int(c["aggregate_gcd"])
            need((g in factors) if hit else g==1,"powered torus width aggregate")
            for u,v,divisor,cofactor in c["proper"]:
                p,q = int(divisor),int(cofactor)
                need(0<u<c["width"] and 0<abs(v)<c["width"] and p==g and {p,q}==factors
                     and 1<p<n and n%p==0 and n//p==q,"powered torus signed exact division")
                witnesses += 1
            if hit:
                split_seeds.append(seed)
    width_sha = hashlib.sha256(data).hexdigest()
    if len(rows)==len(schedule):
        need(not partial and width_sha=="2f253aeb2649140d0b85e142e877d3e81ff49c0902a5bb143596608a17288745",
             "powered torus sealed width digest")

    companion = HERE/"held-powered-torus-shifts-gcd.json"
    shifts = {}
    if companion.is_file():
        need(sha(companion)=="3b3f94b95cfc57350d89f62450c590a3164169fb3a5939b45f973ed9aa5a37ba",
             "powered torus shifted receipt digest")
        shifted = read(companion)
        seal = HERE/"held-powered-torus-shifts-seal.json"
        need(sha(seal)==shifted["seal_sha256"] and [r["id"] for r in shifted["rows"]]==list(seeds)[:2],
             "powered torus shifted inputs")
        frozen = read(seal)["rows"]
        need([r["id"] for r in frozen]==list(seeds)[:2],"powered torus shift-plan inputs")
        for r,declared in zip(shifted["rows"],frozen):
            label = r["id"]
            n = int(manifest[label])
            total = 5 if label=="family-512" else 0
            need(declared["n"]==manifest[label] and len(declared["shifts"])==r["shift_pairs"]==64 and
                 r["width"]==8 and r["short_relation_exceptions"]==[] and
                 r["unshifted"]=={"whole":[[0,0]],"proper":[]},"powered torus shifted baseline")
            trials = []
            for event in r["shifted_exceptions"]:
                trial = event["trial"]
                need(0<=trial<64 and event["proper"],"powered torus shifted trial")
                trials.append(trial)
                for i,j,divisor in event["proper"]:
                    p = int(divisor)
                    need(0<=i<8 and 0<=j<8 and 1<p<n and n%p==0 and {p,n//p}==factors,
                         "powered torus shifted determinant division")
            need(len(trials)==len(set(trials))==r["successful_shifted_trials"]==total and
                 r["first_shifted_hit"]==(min(trials) if trials else None) and
                 len(r["verified_splits"])==int(bool(total)),"powered torus shifted success count")
            for divisor,cofactor in r["verified_splits"]:
                p,q = int(divisor),int(cofactor)
                need({p,q}==factors and n%p==0 and n//p==q,"powered torus shifted cofactor")
            shifts[label] = dict(successes=total,trials=64)
    complete = len(rows)==len(schedule) and bool(shifts)
    return ("verified" if complete else "in_progress_receipt"),dict(
        closed_rows=len(rows),pending_rows=schedule[len(rows):],partial_tail=partial,width_sha256=width_sha,
        structured_split_seeds=split_seeds,distinct_split_moduli=int(bool(split_seeds)),signed_witnesses=witnesses,
        shift_receipt=companion.name,shift_counts=shifts)


def conventional_full():
    folder = HERE/"historical-rsa100-ecm-full"
    manifest_path = HERE/"historical-rsa100-ecm-manifest.json"
    pin = "9d5e9e40ab23fe51f5635b952160e71ef7a644f6900d118850501467386e380c"
    if not (folder/"mirror.json").is_file():
        return "awaiting_mirror", {"manifest_sha256":pin}
    frozen = read(manifest_path)
    launch = read(folder/"launch.json")
    observer = read(folder/"observer-launch.json")
    mirror = read(folder/"mirror.json")
    allocation = read(folder/"cpu-allocation.json")
    progress = read(folder/"progress.json")
    need(sha(manifest_path) == sha(folder/"freeze.json") == mirror["manifest_sha256"] == observer["manifest_sha256"] == pin,
         "conventional freeze differs")
    need(all(Path(n).name == n and sha(HERE/n) == h for n,h in launch["sources"].items()) and
         launch["sources"]["historical-rsa100-ecm-run.py"] == frozen["driver_sha256"] and
         launch["sources"]["historical-rsa100-share.py"] == frozen["allocation_source_sha256"] and
         launch["sources"][manifest_path.name] == pin, "conventional launch provenance differs")
    reader = HERE/"historical-rsa100-ecm-collect.py"
    need(sha(reader) == observer["collector_sha256"] and mirror["tensor_credit"] == 0, "collector identity differs")
    need(progress["deadline_epoch"] == frozen["deadline_epoch"] == frozen["start_epoch"] + 36000 and
         launch["declared_conventional_cpus"] == allocation["conventional_cpus"] == frozen["cpu_set"] and
         launch["declared_tensor_cpus"] == allocation["tensor_cpus"] and
         not set(allocation["tensor_cpus"]).intersection(allocation["conventional_cpus"]) and
         allocation["original_arithmetic_and_deadline_unchanged"], "deadline or recorded CPU allocation differs")
    n = int(frozen["input"]["n"])
    need(hashlib.sha256(str(n).encode()).hexdigest() == frozen["input"]["sha256"], "conventional decimal differs")
    verified = runpy.run_path(str(reader))["read_verified"](folder)
    latest, candidates = {}, {}
    states = Counter()
    attempts = Counter()
    for name, disposition in verified.items():
        r = read(folder/name)
        idx, attempt = r["index"], r["attempt"]
        need(type(idx) is int and 0 <= idx < len(frozen["sigmas"]) and type(attempt) is int and attempt > 0 and
             name==f"row-{idx:02d}-attempt-{attempt:02d}.json" and
             r["status"] == disposition and disposition in {"clear","error","interrupted","hit"} and
             r["input_sha256"] == frozen["input"]["sha256"] and r["sigma"] == frozen["sigmas"][idx] and
             (r["B1"],r["B2"]) == (frozen["B1"],frozen["B2"]) and r["driver_sha256"] == frozen["driver_sha256"] and
             r["executable_sha256"] == frozen["executable_files"][frozen["executable"]] and
             r["library_sha256"] == frozen["executable_files"][frozen["library"]], "completed curve identity differs")
        ck = read(folder/"verified"/name)
        need(all(ck["logs"][s]["raw_sha256"] == r[s+"_sha256"] for s in ("stdout","stderr")), "original-log commitment differs")
        factors = list(map(int,r["proper_divisors"]))
        need(bool(factors) == (disposition == "hit") and all(1 < d < n and n % d == 0 for d in factors),
             "reported proper divisor failed exact division")
        if factors:
            candidates[(idx,attempt)] = factors
        attempts[idx] += 1
        states[disposition] += 1
        if idx not in latest or attempt > latest[idx][0]:
            latest[idx] = (attempt,disposition)
    # The collector commits immutable pages ahead of its per-poll heartbeat.
    need(len(verified) >= mirror["verified_attempt_rows"] and all(states[k]>=v for k,v in mirror["attempt_states"].items()),
         "immutable receipts missing from mirror")
    active_indices = progress["active_indices"]
    need(len(set(active_indices)) == len(active_indices) and all(0<=i<len(frozen["sigmas"]) for i in active_indices),
         "duplicate or invalid active index")
    missing_attempts = sum(last-attempts[idx] for idx,(last,_) in latest.items())
    latest_states = Counter(s for _,s in latest.values())
    now_state, beat = heartbeat(mirror["captured_epoch"],195)
    try:
        os.kill(observer["observer_pid"],0)
        observer_alive = True
    except ProcessLookupError:
        observer_alive = False
    details = dict(scope="ARSE-100 conventional comparison",manifest_sha256=pin,launch_sha256=sha(folder/"launch.json"),
                   original_deadline_utc=datetime.fromtimestamp(frozen["deadline_epoch"],timezone.utc).isoformat(),
                   latest_mirror_utc=datetime.fromtimestamp(mirror["captured_epoch"],timezone.utc).isoformat(),
                   progress_utc=datetime.fromtimestamp(progress["utc_epoch"],timezone.utc).isoformat(),
                   observer_pid=observer["observer_pid"],observer_alive=observer_alive,mirror_age_s=beat["heartbeat_age_s"],
                   immutable_attempt_receipts=len(verified),unique_indices_with_finished_attempt=len(latest),
                   unique_completed_curves=latest_states["clear"]+latest_states["hit"],
                   extra_recorded_attempts=len(verified)-len(latest),missing_earlier_attempt_receipts=missing_attempts,
                   all_attempt_states=dict(states),latest_state_per_index=dict(latest_states),
                   active_at_progress_snapshot=len(active_indices),pending_at_progress_snapshot=progress["pending"],
                   conventional_cpus=len(allocation["conventional_cpus"]),earlier_campaign_cpus=len(allocation["tensor_cpus"]),
                   collector_backlog=mirror["backlog"],allocation_state=allocation["state"],tensor_credit=0)
    # The independent thread census can arrive before, or separately from, the wrapper's restoration receipt.
    thread = folder/"thread-allocation.json"
    if thread.is_file():
        th = read(thread)
    else:
        reports = sorted((HERE/"historical-rsa100-ecm-independent").glob("thread-recheck-*.json"))
        th = read(reports[-1]).get("thread_companion",{}) if reports else {}
    if th:
        need(th["source_sha256"] == read(folder/"thread-allocation-launch.json")["source_sha256"] and
             th["allocation_source_sha256"] == frozen["allocation_source_sha256"],
             "all-thread restoration authority differs from launch")
    details["all_thread_state"] = th.get("state","awaiting_receipt")
    restored = (allocation["state"]=="restored" and th.get("state")=="restored" and "restoration" in th)
    if restored:
        prior_masks = {tuple(sorted(root["before"])) for root in allocation["roots"]}
        need(all(tuple(sorted(t["after"])) in prior_masks for t in th["restoration"]),
             "thread restoration record includes a mask outside the original root allocations")
        details["surviving_thread_masks_receipted"] = len(th["restoration"])
    details["all_thread_restoration_receipted"] = restored
    winner_path = folder/"winner.json"
    summary_path = folder/"summary.json"
    if candidates or winner_path.is_file():
        details["exact_division_candidate_attempts"] = len(candidates)
        if not winner_path.is_file():
            return "candidate_readback_due", details
        win = read(winner_path)
        div = int(win["factor"])
        need(win["input"]==frozen["input"] and 1<div<n and divmod(n,div)==(int(win["cofactor"]),0)
             and win["multiplication_verified"] is True and win["sigma"]==frozen["sigmas"][win["index"]],
             "winner exact division or identity differs")
        tag = win["index"], win["row"]["attempt"]
        if tag not in candidates:
            return "awaiting_mirror", details
        need(div in candidates[tag] and read(folder/f"row-{tag[0]:02d}-attempt-{tag[1]:02d}.json")==win["row"],
             "winner differs from its immutable attempt")
        replay_path = folder/"independent-replay.json"
        if not replay_path.is_file():
            return "candidate_readback_due", details
        replay = read(replay_path)
        need(replay["verified"] is True and replay["returncode"]==0 and
             int(replay["factor"])==div and replay["decimal_sha256"]==frozen["input"]["sha256"] and
             replay["original_sigma"]==replay["replay_sigma"]==win["sigma"],"independent replay differs")
        details.update(independently_verified_proper_divisor=True, independent_replay_sha256=sha(replay_path))
    if summary_path.is_file():
        terminal = read(summary_path)
        details["terminal_state"] = terminal["status"]
        if terminal["status"] not in {"hit","deadline","complete"}:
            return "review",details
        need(terminal["deadline_epoch"]==frozen["deadline_epoch"] and terminal["scope"]==frozen["scope"],
             "terminal settings differ")
        if mirror["backlog"] or len(terminal["rows"])>len(latest):
            return "awaiting_mirror",details
        grade = {}
        for row in terminal["rows"]:
            i,a = row["index"], row["attempt"]
            need(i not in grade and (a,row["status"])==latest.get(i) and
                 read(folder/f"row-{i:02d}-attempt-{a:02d}.json")==row,"summary curve differs or is duplicated")
            grade[i]=(a,row["status"])
        need(grade==latest and bool(candidates)==(terminal["status"]=="hit"),"terminal summary counts disagree")
        if terminal["status"]=="complete":
            need(len(grade)==len(frozen["sigmas"]),"full-completion summary omitted indices")
        if missing_attempts or states["error"] or th.get("state")=="owner_missing_requires_reconciliation":
            return "review",details
        return ("verified" if restored else "awaiting_all_thread_restoration"),details
    if not observer_alive:
        return ("orphaned" if now_state=="stale" else "recheck_pid"),details
    if states["error"] or th.get("state")=="owner_missing_requires_reconciliation":
        return "review",details
    if time.time()>frozen["deadline_epoch"]+195:
        return "awaiting_terminal_receipt",details
    progress_state,_ = heartbeat(progress["utc_epoch"],195)
    return ("stale" if "stale" in (now_state,progress_state) else "active"),details


def generated_section_continuation():
    folder = HERE / "small-arse-curve-section-20261217/remote-continuation-20261217T161140Z"
    details = runpy.run_path(str(HERE / "historical-section-continuation.py"))["audit"](folder)
    details["verifier_sha256"] = sha(HERE / "historical-section-continuation.py")
    return details["state"], details


def generated_section_pilot():
    """Receipt-only check of the sealed first generated pilot; never load its arithmetic."""
    folder = HERE / "small-arse-curve-section-20261217"
    stages = (
        ("awaiting_protocol", ("public-inputs.json", "generation-receipt.json", "pilot-freeze.json", "pilot-calibration.json")),
        ("awaiting_terminal_receipt", ("pilot-rows.jsonl", "pilot-summary.json")),
        ("awaiting_grade", ("pilot-independent-grade.json", "grade-results.py")),
        ("awaiting_cost_grade", ("independent-cost-grade.json",)),
    )
    for state, names in stages:
        missing = [name for name in names if not (folder / name).is_file()]
        if missing:
            return state, dict(missing=missing, private_grading_file_accessed=False)
    # Fixed allowlists must not follow a receipt's private grading filename.
    sources = {"small-arse-curve-section-20261217/run-pilot.py", "torsor-coordinate-jump.py", "torsor-coordinate-walk.py"}
    missing = sorted(name for name in sources if not (HERE / name).is_file())
    if missing:
        return "awaiting_sources", dict(missing=missing, private_grading_file_accessed=False)
    names = {name for _, group in stages for name in group} | {"run-pilot.py"}
    payloads = {name: (folder / name).read_bytes() for name in names}
    hashes = {name: hashlib.sha256(value).hexdigest() for name, value in payloads.items()}
    objects = {name: json.loads(value) for name, value in payloads.items() if name.endswith(".json")}
    public, generation = objects["public-inputs.json"], objects["generation-receipt.json"]
    freeze, calibration = objects["pilot-freeze.json"], objects["pilot-calibration.json"]
    summary, arithmetic = objects["pilot-summary.json"], objects["pilot-independent-grade.json"]
    cost = objects["independent-cost-grade.json"]
    need(hashes["pilot-independent-grade.json"] == "c451c3719c5588025c14543fc865ed33899635ea25d039ab6d8bb6aacba02acd" and
         hashes["independent-cost-grade.json"] == "a2ff27014914e008932a37d615e598995dba70f5ea28e44afc2f13756e98b4a7",
         "generated pilot sealed grade receipt changed")
    need(hashes["public-inputs.json"] == generation["public_manifest_sha256"] == freeze["public_manifest_sha256"], "generated pilot manifest binding differs")
    need(public["grading_sha256"] == generation["grading_sha256"] == arithmetic["saved_generation_factors_sha256"], "generated pilot declared grading commitment differs")
    need(set(freeze["source_sha256"]) == sources, "unexpected generated pilot source set")
    source_hashes = {name: sha(HERE / name) for name in sources}
    need(source_hashes == freeze["source_sha256"] == calibration["source_sha256"] == cost["source_sha256"], "generated pilot source binding differs")
    need(calibration["checks_passed"] is True and hashes["pilot-calibration.json"] == freeze["calibration_sha256"], "generated pilot calibration binding differs")
    need(summary["state"] == arithmetic["run_state"] == "wall_budget" and summary["failure"] is None and summary["source_hashes_unchanged"] is True, "generated pilot terminal state differs")
    need(hashes["pilot-freeze.json"] == summary["freeze_sha256"] and hashes["pilot-rows.jsonl"] == summary["rows_sha256"], "generated pilot terminal binding differs")
    need(arithmetic["state"] == cost["state"] == "verified", "generated pilot grades are not verified")
    for key, name in (("public_manifest_sha256", "public-inputs.json"), ("freeze_sha256", "pilot-freeze.json"),
                      ("rows_sha256", "pilot-rows.jsonl"), ("summary_sha256", "pilot-summary.json"), ("grader_sha256", "grade-results.py")):
        need(arithmetic[key] == hashes[name], "generated pilot arithmetic grade binding differs")
    cost_names = {"public-inputs.json", "pilot-freeze.json", "pilot-calibration.json", "pilot-rows.jsonl", "pilot-summary.json", "run-pilot.py"}
    need(cost["artifact_sha256"] == {name: hashes[name] for name in cost_names}, "generated pilot cost grade binding differs")
    inputs = {row["name"]: row for row in public["inputs"]}
    need(len(inputs) == generation["input_count"] == 5 and list(inputs) == freeze["input_names"], "generated pilot input list differs")
    planned = [(name, seed, a, bound) for seed in freeze["seeds"] for a in freeze["a_values"] for name in freeze["input_names"] for bound in freeze["bounds"]]
    need(len(planned) == freeze["planned_cells"] == summary["planned_cells"] == 480, "generated pilot matrix size differs")
    lines = payloads["pilot-rows.jsonl"].splitlines(keepends=True)
    need(bool(lines) and all(line.endswith(b"\n") for line in lines), "generated pilot incomplete terminal row")
    rows = [json.loads(line) for line in lines]
    identities = [tuple(row[k] for k in ("name", "seed", "a", "bound")) for row in rows]
    need(identities == planned[:len(rows)] and len(set(identities)) == len(rows) and len(rows) % 3 == 0, "generated pilot rows are not complete canonical prefix groups")
    need(summary["counts"] == dict(Counter(row["state"] for row in rows), completed_cells=len(rows)), "generated pilot summary counts differ")
    for row in rows:
        need(row["input_sha256"] == inputs[row["name"]]["n_sha256"] and row["clock_sha256"] == freeze["clocks"][str(row["bound"])]["sha256"], "generated pilot row binding differs")
    models = len({(row["name"], row["seed"], row["a"]) for row in rows})
    need(len(rows) == arithmetic["verified_cells"] == cost["matrix"]["completed_cells"] == 201 and
         models == arithmetic["verified_curve_models"] == cost["matrix"]["complete_curve_groups"] == 67 and
         sum(len(row["results"]) for row in rows) == arithmetic["verified_section_gcds"] == 2412 and
         sum(len(row["witnesses"]) for row in rows) == arithmetic["verified_witness_records"] == 62, "generated pilot grade counts differ")
    need(cost["matrix"]["planned_cells"] == 480 and cost["matrix"]["not_started_cells"] == 480-len(rows) == 279, "generated pilot unstarted count differs")
    for key in ("shared_geometry_cpu_s", "multiply_cpu_s", "sections_cpu_s", "cell_compute_cpu_s"):
        need(all(math.isfinite(row[key]) and row[key] >= 0 for row in rows) and
             math.isclose(math.fsum(row[key] for row in rows), cost["timings"][key], abs_tol=1e-6), "generated pilot recorded costs differ")
    need(math.isclose(summary["sum_cell_compute_cpu_s"], cost["timings"]["cell_compute_cpu_s"], abs_tol=1e-6) and
         summary["total_process_cpu_s"] == cost["timings"]["total_process_cpu_s"] and summary["wall_seconds"] == cost["timings"]["wall_seconds"], "generated pilot summary timing differs")
    need(freeze["wall_budget_seconds"] == 300 and freeze["deadline_check"] == "between complete three-bound curve groups" and summary["wall_seconds"] >= 300, "generated pilot soft cutoff differs")
    return "verified", dict(artifact_sha256=hashes, source_sha256=source_hashes, completed_cells=201, planned_cells=480,
        unstarted_cells=279, complete_curve_groups=67, verified_section_gcds=2412, archived_witness_records=62,
        total_process_cpu_s=summary["total_process_cpu_s"], wall_seconds=summary["wall_seconds"], wall_budget_seconds=300,
        hard_300_second_limit_met=summary["wall_seconds"] <= 300, private_grading_file_accessed=False,
        scope="Receipt integrity only; no runner/grader import or arithmetic execution. The 300s cutoff is between groups; 279 unstarted cells remain unobserved. Scalar caches are shared across bounds and section CPU is joint, not per method.")


def block_two_provenance():
    folder = ROLL / "block-00002"
    details = runpy.run_path(str(HERE / "historical-block-provenance.py"))["audit"](folder)
    if details["state"] == "candidate_readback_due":
        return "candidate_readback_due", details
    summary_path = folder / "summary.json"
    if not summary_path.is_file():
        return "awaiting_terminal_receipt", details
    summary = read(summary_path)
    freeze = read(folder / "freeze.json")
    expected = {tuple(row[:3]): row[3] for row in summary["counts"]}
    need(len(expected) == len(summary["counts"]), "duplicate terminal count")
    observed = {tuple(row[:3]): row[3] for row in details["ledger_snapshot"]["input_counts"]}
    if expected != observed:
        return "awaiting_mirror", details
    need(summary["block"] == 2 and summary["state"] == "deadline" and
         set(summary["active"]) == set(freeze["policy"]["workers"]) and
         all(v == 0 for v in summary["active"].values()) and
         not any(state == "running" and count for (_, _, state), count in observed.items()),
         "unexpected block 2 terminal state")
    for key in ("start", "deadline"):
        need(summary[key] == datetime.fromtimestamp(freeze[key], timezone.utc).isoformat(timespec="seconds"),
             "block 2 terminal clock differs from freeze")
    need(datetime.fromisoformat(summary["utc"]) >= datetime.fromisoformat(summary["deadline"]),
         "block 2 terminal timestamp precedes deadline")
    terminal_path = folder / "terminal-audit.json"
    if not terminal_path.is_file():
        return "awaiting_terminal_receipt", details
    wal_path = folder / "trials.sqlite3-wal"
    if wal_path.exists() and wal_path.stat().st_size:
        details["terminal_binding_pending"] = "WAL-visible prefix must become a sealed standalone ledger."
        return "awaiting_mirror", details
    terminal = read(terminal_path)
    need(terminal["block"] == 2 and terminal["state"] == "deadline" and
         terminal["source_sha256"]["summary.json"] == sha(summary_path) and
         terminal["source_sha256"]["freeze.json"] == sha(folder / "freeze.json") and
         terminal["source_sha256"]["trials.sqlite3"] == sha(folder / "trials.sqlite3"),
         "block 2 terminal audit binding differs")
    return "verified", details


# These are actions on existing evidence, including actions the check performs
# now and each owner's next review when an artifact arrives.
PURPOSE = {
 "generated-section-continuation": ("Preserve the frozen continuation's common-input matrix, source provenance and nonduplicated cost accounting.", "Frozen archive and deployment; current collector prefix and liveness; complete terminal receipts and separately bound arithmetic/cost grades for final certification.", "Validate the existing public commitments and canonical row prefix without executing arithmetic; preserve the original worker and collector, reconcile missing/stale/partial receipts with their owner, and require both bound grades after normal closure."),
 "generated-section-pilot": ("Preserve the completed generated-input pilot's matrix, arithmetic-grade commitments and cost accounting.", "Public manifest, frozen sources, complete terminal rows, summary and both sealed independent grades.", "Rehash allowlisted public evidence, reconcile complete matrix-prefix groups and recorded counts/costs, and retain soft-cutoff and unstarted-cell scope without rerunning arithmetic."),
 "block-two-provenance": ("Bind any block 2 split claim to its frozen input, assigned seed, implementation and discovery row.", "Verified source archive and a consistent mirrored ledger prefix; separate replay evidence for any candidate.", "Verify all archived source commitments and input/seed/parameter mappings; on a candidate preserve an independently inspectable reference replay receipt."),
 "gaussian-residual-pair": ("Verify the elliptic comparisons and the Gaussian section on matched-order and rank-two controls.", "Frozen menus, newline-complete ledgers, independent grades and the separate baseline receipts.", "Check the recorded divisors, orders and Williams witnesses. Reconcile the public repeat and the GRK01 raw slots, square classes and cleared baselines."),
 "conventional-full": ("Account for distinct ARSE-100 conventional curves and all recorded attempts, with zero tensor credit.", "Frozen decimal and source hashes, observer-verified logs, progress and independent replay or terminal receipts.", "Reconcile costs and distinct indices, verify any candidate by division and independent same-curve replay, then verify both allocation restoration receipts."),
 "kummer-two-windows": ("Measure two elliptic windows on one numerical target, with a second base on a quadratic twist.", "The two committed modulus-only comparisons and the shared-target historical probability grade.", "Reconcile the common target, exact residues and CPU for both windows at the written width."),
 "paired-torsor-rigidity": ("Compare translated conic slopes and a cyclic shift on a matched control and a challenge.", "Public decimal manifest, 64 slope draws per input and the paired resultant ledger.", "Verify both sets of signed quadratics, 2,016 unit resultants per arm, chart guards and the sealed ledger digest."),
 "powered-torus-width": ("Recover the structured modulus with three deterministic origins and check the matched comparisons.", "Generated and public decimal manifests, the sealed width ledger and the 64-shift companion.", "Check eight input/seed rows, exact division of every signed witness, and shifted trial counts on both generated controls."),
 "torus-capacity": ("Measure a larger consecutive signed window and the cost of additional giant chunks.", "Eight frozen public numerical jobs and complete per-process receipts.", "Mirror the next complete row, check exact residues, then compare CPU and resident memory with certified coverage."),
 "ecm50-cost": ("Price conventional curve and polynomial stages at the documented 50-digit scale on RSA-100.", "Frozen public sigmas, committed existing executable and verbose per-attempt receipts.", "Read complete rows, verify any proper divisor and compare measured cost with the declared model separately from tensor results."),
 "kummer-clock-pair": ("Measure two smoothness cutoffs with the same elliptic curve and numerical target on each input.", "Four complete public-input timing rows at the two cutoffs.", "Verify the next complete row, then compare the paired costs against the independently graded control incidence."),
 "matched": ("Count each frozen matched-control seed once and grade terminal divisor evidence.", "Frozen local ledger; independent terminal audit for a completed run.", "Recheck the next local ledger record or validate its terminal audit."),
 "historical-local": ("Keep the named historical control's count independent from matched controls.", "Frozen local ledger; terminal observer report if the run has closed.", "Reconcile the next ledger snapshot or validate its own terminal report."),
 "first-block": ("Preserve the original seed sample and comparison counts across checkpoints.", "Latest mirrored replication receipt and prior guest-agreed prefix.", "Verify the next immutable prefix and grade the first block's independent terminal receipt when it arrives."),
 "guest": ("Verify that statistics use the same ordered record bytes on the guest and mirror.", "Read-only connection settings, or the last agreed commitment for offline checks.", "Compare the guest prefix and liveness observations with the local copy."),
 "rolling": ("Keep each block's counts attributable to its frozen numerical experiment.", "Dispatcher snapshot and local mirrors of any numbered blocks.", "Grade each newly sealed block and reconcile the block sequence."),
 "bench": ("Reproduce costs on the same 1,536 batches and verify control-release provenance.", "Frozen benchmark rows, timing grade and release manifests.", "Recompute the timing grade and validate the existing control receipts."),
 "decoder-qa": ("Require exact division and reproduction of the original section outcome on positive controls.", "Sealed positive fixture grade from the reference and GMP implementations.", "Recheck all reported positive witnesses against the bounded fixture moduli."),
 "gc-local": ("Distinguish physical arithmetic cost from deferred Python cleanup on identical coordinates.", "Both collection modes on each of three fixed clocks.", "Match each paired final record to its archived coordinate commitment."),
 "comparison": ("Measure individual and pooled comparison costs on fixed RSA-250 arithmetic.", "Identical archived operands, outcomes and all five timed repeats.", "Validate each completed timing row against its frozen payload."),
 "scale-comparison": ("Compare three implementations of the same signed-section tests at the three clocks.", "Original scale comparison grade and final per-clock timing rows.", "Validate all section outcomes and report paired median process CPU by clock."),
 "gmp-handoff": ("Verify identical outputs on an isolated closed-block handoff.", "Backend release, independent historical and positive grades, and sealed handoff.", "Validate source commitments, the two profile replays and zero rows added after closure."),
 "gmp-rows": ("Verify the arithmetic of every historical full-row replay against its original record.", "Nine signed-off replay lines, local source payloads and final grade.", "Recompute equality on the ordered hit lists, coordinates and every section."),
 "dispatcher-reload": ("Record which dispatcher version handles later blocks and preserve first-block provenance.", "Idle reload receipt, validated smoke release and timestamped dispatcher snapshots.", "Correlate the recorded reload with the observed dispatcher and original first-block supervisor."),
 "sibling-section": ("Test exact joint evaluation of F(X) and F(gX) with each section witness and its original ordering preserved.", "Paired reference and sibling receipts for the three fixed RSA-250 clocks under both written profiles.", "Match each historical source and its ordered operand commitments, then check all section outcomes and single group charges."),
 "group-reporting": ("Attribute comparison work exactly once when individual members of a jointly measured group have null durations.", "Sealed reporting QA for valid groups, legacy numeric rows and malformed partitions.", "Check null per-member times, a complete nonoverlapping ordered partition, one CPU/wall charge per group and rejection of invalid timings."),
 "registered-handoff": ("Preserve the exact reference arithmetic, ordered witnesses and grouped costs in a reproducible fixture.", "The content-addressed source and QA snapshot and its isolated handoff receipt.", "Check all six frozen hashes and the isolated grade, including preserved tuples, original-witness divisions and stale-receipt rejection."),
 "registered-installation": ("Identify the exact installed comparison revision and the unchanged first-block sample at the time of installation.", "Owner-issued installed receipt, isolated QA, guest packaging receipt and the original first-block freeze.", "Match the old and new dispatcher identities, frozen deadlines and source hashes; read later use separately from numbered block records."),
 "registered-comparison": ("Verify equivalent comparison output, including whole equalities, duplicate operands and fallback cases.", "The complete independent regression receipt for the three published-control rows and the exception fixtures.", "Grade each frozen column and each specified exception against the original comparator."),
 "resume-fixture": ("Test whether an interruption preserves the frozen arithmetic sample and its original witness.", "The owner's sealed isolated checkpoint/resume QA receipt, including pre/post commitments.", "Compare completed tuple commitments, pending ordinal identity and original decoder replay evidence."),
 "first-block-continuation": ("Preserve the original experiment across its implementation change and verify actual backend provenance.", "The three transition receipts and a mirror through every pre-change assignment and the first eight marked rows.", "Recompute each completed tuple and payload commitment, check the original seed mapping, grade retry identities and verify backend markers on actual rows."),
 "production-use": ("Establish which arithmetic implementation produced a real production observation.", "A numbered block freeze and its first completed mirrored tensor row.", "Match the frozen backend and release, then read the actual row's backend marker."),
}


def inventory():
    return [
        ("generated-section-continuation","benchmark thread 01a2848c-70a5-7e10-913c-d12c5de6ac9f","small-arse-curve-section-20261217/remote-continuation-20261217T161140Z/deployment-protocol.json","small-arse-curve-section-20261217/remote-continuation-20261217T161140Z/independent-cost-grade.json",generated_section_continuation),
        ("generated-section-pilot","benchmark thread 01a2848c-70a5-7e10-913c-d12c5de6ac9f","small-arse-curve-section-20261217/pilot-freeze.json","small-arse-curve-section-20261217/independent-cost-grade.json",generated_section_pilot),
        ("block-two-provenance","benchmark thread 01a2848c-70a5-7e10-913c-d12c5de6ac9f","historical-block-provenance.py","historical-dec17-recovery-checks/block-00002-provenance-*.json",block_two_provenance),
        ("gaussian-residual-pair","kummer_quadratic_batch","gaussian-residual-pair-menu.json and gaussian-two-{role,rank}-seal.json","Gaussian search, repeat, raw, grade and baseline receipts",gaussian_residual_pair),
        ("conventional-full","root and throughput_audit","historical-rsa100-ecm-full/freeze.json","historical-rsa100-ecm-full/summary.json",conventional_full),
        ("torus-capacity","root","historical-torus-capacity-dec17/freeze.json","historical-torus-capacity-dec17/row-*.json",torus_capacity),
        ("ecm50-cost","root and curve_budget","historical-ecm50-cost-pilot-manifest.json","historical-ecm50-cost-pilot/summary.json",ecm50_cost),
        ("kummer-clock-pair","cm_grade_known","torsor-four-slot-inputs.jsonl","historical-kummer-clock-repeat-262144.jsonl",kummer_clock_pair),
        ("kummer-two-windows","cm_grade_known","torsor-four-slot-inputs.jsonl","historical-kummer-paired-twist-{timing,rsa100}.jsonl",kummer_two_windows),
        ("paired-torsor-rigidity","cm_grade_known","torsor-four-slot-inputs.jsonl","linked-torsor-paired-slope-rigidity.jsonl",paired_torsor_rigidity),
        ("powered-torus-width","cm_grade_known","held-powered-torus-width.py","held-powered-torus-width.jsonl and held-powered-torus-shifts-gcd.json",powered_torus_width),
        ("matched","challenge_section_run","linked-torsor-ten-hour/trials.sqlite3","linked-torsor-ten-hour/terminal-audit.json",lambda:local_run("linked-torsor-ten-hour")),
        ("historical-local","challenge_section_run","historical-rsa280-dec17/trials.sqlite3","historical-rsa280-dec17/reports/terminal-*.json",lambda:local_run("historical-rsa280-dec17")),
        ("first-block","root","historical-dec17-remote-long/replication.json","historical-dec17-remote-long/terminal-audit.json",first_block),
        ("guest","root","historical-interruption-check.py","historical-dec17-interruption-audit.json",guest),
        ("rolling","root","historical-dec17-continuous/status.json","historical-dec17-continuous/block-*/terminal-audit.json",rolling),
        ("bench","throughput_audit","historical-first384-timing.py","historical-dec17-remote-long/first384-timing.json",validations),
        ("decoder-qa","clock_benchmark","cpu-gmp-clock/full-row-replay/positive-grade.py","cpu-gmp-clock/full-row-replay/positive-grade.json",decoder_fixture),
        ("gc-local","root","historical-tensor-gc-timing.py","historical-dec17-remote-long/gc-timing-local.json",lambda:gc_pair(FIRST/"gc-timing-local.json")),
        ("comparison","challenge_section_run","rsa250-four-axis-comparison-cost.py","rsa250-four-axis-comparison-cost.json",comparison),
        ("scale-comparison","challenge_section_run","rsa250-four-axis-scale-product.py","rsa250-four-axis-scale-product.json",lambda:comparison(True)),
        ("dispatcher-reload","root","historical-continuous.py","historical-continuous-gmp-deployment.json",dispatcher_reload),
        ("sibling-section","challenge_section_run","historical-cycle-registered-sections.py","historical-cycle-registered-sections-audit.json",sibling_section_audit),
        ("group-reporting","clock_benchmark","historical-cycle-registered-report-grade.py","historical-cycle-registered-report-grade.json",group_reporting_audit),
        ("registered-handoff","clock_benchmark","historical-cycle-registered-release.json","historical-continuous-registered-check.json",registered_handoff),
        ("registered-installation","root","historical-cycle-registered-release.json","historical-continuous-registered-deployment.json",registered_installation),
        ("registered-comparison","challenge_section_run","scaled-product-registered-comparator.py","scaled-product-registered-comparator-audit.json",registered_comparison),
        ("resume-fixture","clock_benchmark","cpu-gmp-clock/full-row-replay/fast-resume-grade.py","cpu-gmp-clock/full-row-replay/fast-resume-grade.json",resume_fixture),
        ("first-block-continuation","throughput_audit","historical-dec17-remote-long/cpu-clock-checkpoint.json","historical-dec17-remote-long/cpu-clock-continuation-audit.json",first_block_continuation),
        ("production-use","root","historical-dec17-continuous/status.json","historical-dec17-continuous/block-00001/freeze.json",production_use),
        ("gmp-handoff","root","historical-continuous.py","historical-continuous-handoff-gmp.json",gmp_handoff),
        ("gmp-rows","clock_benchmark","cpu-gmp-clock/full-row-replay/run.py","cpu-gmp-clock/full-row-replay/grade.json",gmp),
    ]


def main():
    rows=inventory()
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only",choices=[r[0] for r in rows])
    parser.add_argument("--save",action="store_true",help="also write a unique dated local JSON receipt")
    args=parser.parse_args()
    now=datetime.now(timezone.utc)
    checks=[]
    for item,owner,source,receipt,check in rows:
        if args.only and item!=args.only: continue
        try:
            state,details=check()
        except (ValueError,TypeError,KeyError,IndexError,FileNotFoundError,sqlite3.Error,AssertionError,OSError,subprocess.SubprocessError) as error:
            state="review"
            details={"exception":type(error).__name__}
            if type(error) is ValueError and not isinstance(error,json.JSONDecodeError):
                details["check"]=str(error)[:120]
        checks.append(dict(item=item,owner=owner,state=state,source=source,receipt=receipt,
                           check_command=f"python3 historical-recollect.py --only {item}",details=details))
    by_id={v["item"]:v for v in checks}
    if "guest" in by_id and "gmp-handoff" in by_id:
        presence=by_id["guest"]["details"].get("processes",{}).get("gmp_handoff",{})
        item=by_id["gmp-handoff"]
        if item["state"]=="awaiting_integration" and presence:
            if presence.get("state")=="guest_receipt_present":
                item["state"]="awaiting_mirror"
            elif presence.get("pid_present"):
                item["state"]="active"
            else:
                item["state"]="orphaned" if presence.get("heartbeat_age_s",0)>1800 else "recheck_pid"
    if "guest" in by_id and "first-block" in by_id:
        flags=by_id["guest"]["details"].get("processes",{}).get("first_block_receipts",{})
        if flags:
            by_id["first-block"]["details"]["guest_receipt_flags"]=flags
            if flags["error_reported"] or (flags["candidate"] and not flags["winner"]):
                by_id["first-block"]["state"]="candidate_readback_due" if flags["candidate"] else "review"
    for entry in checks:
        purpose,prerequisites,action=PURPOSE[entry["item"]]
        entry["mathematical_purpose"]=purpose
        entry["prerequisites"]=prerequisites
        if entry["state"] in {"sealed","verified"}:
            entry["completed_action"]=action
        else:
            entry["next_action"]=action
            if entry["item"]=="first-block-continuation" and entry["state"]=="verified_guest_awaiting_mirror":
                entry["next_action"]="Once the three mirrored artifacts and the checkpoint prefix arrive, compare their hashes and repeat the independent per-row grade in the local SQLite snapshot."
            if entry["item"]=="dispatcher-reload" and entry["state"]=="new_handoff_awaiting_dispatcher_receipt":
                entry["next_action"]="Check the next owner-issued reload receipt against the newly validated source. Retain the prior revision and its observed scope."
            if entry["item"]=="first-block" and entry["state"] in {"review","candidate_readback_due"}:
                entry["next_action"]="Read the original candidate and error records with the owner. Confirm independent replay and exact division before counting a verified result."
    review=any(v["state"] in {"stale","review","orphaned","recheck_pid","candidate_readback_due","collector_failed","worker_failed","partial_tail","outer_time_limit"} for v in checks)
    report=dict(as_of_utc=now.isoformat(timespec="seconds"),disposition="review" if review else "accounted",
                items=checks,unfinished=[v["item"] for v in checks if v["state"] not in {"sealed","verified"}])
    handoff_record=HERE/"historical-imminent-actions.json"
    if handoff_record.is_file():
        owner=read(handoff_record)
        report["owner_handoff"]={"source":handoff_record.name,"sha256":sha(handoff_record),
                                 "owner":owner["owner"],"updated_utc":owner["updated_utc"],
                                 "expected_receipt":owner["expected_receipt"]}
    guard_note=HERE/"historical-inversion-guard-audit.md"
    if guard_note.is_file():
        report["arithmetic_guard_reference"]={"source":guard_note.name,"sha256":sha(guard_note)}
    data=json.dumps(report,indent=2)+"\n"
    if args.save:
        out=HERE/"historical-dec17-recovery-checks"/(now.strftime("recollect-%Y%m%dT%H%M%S-%fZ")+".json")
        out.parent.mkdir(exist_ok=True)
        with out.open("x") as f: f.write(data)
        print(out,file=sys.stderr)
    sys.stdout.write(data)
    return 2 if review else 0


if __name__=="__main__":
    sys.exit(main())
