"""Run the authorized two-device pilot within one wall-time budget on Linux."""
import argparse
import datetime as dt
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
# Single- and dual-device comparisons on the same first 128 seeds share a row fingerprint.
LEGS = (("smoke",4,255,(0,1)), ("single",128,255,(0,)), ("dual",128,255,(0,1)),
        ("larger-clock",128,2047,(0,1)), ("large-batch",1024,255,(0,1)),
        ("largest-clock",128,8191,(0,1)))


def publish(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    os.replace(tmp, path)


def run(folder, seconds):
    folder.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    smi = subprocess.check_output(["nvidia-smi","--query-gpu=name,driver_version,memory.total",
                                   "--format=csv,noheader"], text=True, timeout=min(10,seconds)).splitlines()
    if len(smi) < 2:
        raise RuntimeError("two visible NVIDIA devices are required")
    allowed = sorted(os.sched_getaffinity(0))[:28]
    os.sched_setaffinity(0, allowed)
    cpu_count = len(allowed)
    for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
        os.environ[key] = "1"
    report = dict(started_utc=dt.datetime.now(dt.timezone.utc).isoformat(), gpu=smi[:2],
                  vcpus=cpu_count, seconds=seconds, completed=[], state="running")
    status = folder / "status.json"
    publish(status, report)
    for label, count, bound, devices in LEGS:
        remaining = seconds - (time.monotonic()-start) - 1
        if remaining <= 0:
            report["state"] = "deadline"
            break
        cmd = [sys.executable,"-IB",str(HERE/"clock-batch.py"),"--backend","cuda",
               "--devices",*map(str,devices),"--workers",str(cpu_count),"--count",str(count),
               "--bound",str(bound),"--ptx",str(HERE/"clock-sm86.ptx")]
        child = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                 text=True, start_new_session=True)
        try:
            output, error = child.communicate(timeout=remaining)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(child.pid,signal.SIGKILL)
            except ProcessLookupError:
                pass
            child.communicate()
            report.update(state="deadline", interrupted_leg=label)
            break
        if child.returncode:
            report.update(state="failed", failed_leg=label, error=error[-2000:])
            break
        row = json.loads(output)
        publish(folder / (label + ".json"), row)
        report["completed"].append(dict(leg=label, seeds=count, B1=bound, devices=devices,
            cpu_s=row["cpu_wall_s"], hybrid_s=row["hybrid_wall_s"],
            cpu_seeds_per_s=count/row["cpu_wall_s"], hybrid_seeds_per_s=count/row["hybrid_wall_s"],
            verified_rows_sha256=row["verified_rows_sha256"], hits=row["hits"]))
        if label == "dual" and row["verified_rows_sha256"] != report["completed"][-2]["verified_rows_sha256"]:
            report.update(state="failed", error="single- and dual-device result fingerprints differ")
            break
        if row["hits"]:
            report.update(state="candidate_for_independent_replay", leg=label)
            break
        publish(status, report)
    else:
        report["state"] = "complete"
    report["wall_seconds"] = time.monotonic()-start
    publish(status, report)
    print(json.dumps(report,indent=2))
    return report["state"] != "failed"


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("directory",type=Path,help="new directory for this pilot")
    p.add_argument("--seconds",type=int,default=600,choices=range(1,601),metavar="1..600")
    options = p.parse_args()
    raise SystemExit(0 if run(options.directory, options.seconds) else 1)
