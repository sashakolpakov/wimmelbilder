"""Profile the unchanged tensor CLI on four fixed, public matched controls (macOS)."""
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

import flint
import psutil

HERE = Path(__file__).resolve().parent
BENCH = HERE / "paired-carry-elliptic-tensor.py"
INDICES = (0, 9, 18, 27)
WORKER = """import flint, runpy, sys
flint.ctx.threads = 1
assert flint.ctx.threads == 1
runpy.run_path(sys.argv[1], run_name='__main__')
"""


def sha(data):
    return hashlib.sha256(data).hexdigest()


def deterministic(row):
    return {k: v for k, v in row.items() if k not in {"wall_seconds", "cpu_seconds"}}


def measure(batches):
    samples = []
    children = []
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        load_before = os.getloadavg()
        driver = resource.getrusage(resource.RUSAGE_SELF)
        tic = time.perf_counter()
        for job, batch in enumerate(batches):
            path = Path(tmp) / str(job)
            with path.open("wb") as out:
                proc = subprocess.Popen([sys.executable, "-B", "-c", WORKER, str(BENCH)],
                                        stdin=subprocess.PIPE, stdout=out)
            proc.stdin.write("".join(n + "\n" for _, n in batch).encode("ascii"))
            proc.stdin.close()
            children.append((proc, psutil.Process(proc.pid), path, batch))
        usage = []
        while any(proc.returncode is None for proc, *_ in children):
            rss = 0
            for proc, monitor, _, batch in children:
                if proc.returncode is not None:
                    continue
                try:
                    rss += monitor.memory_info().rss
                except psutil.NoSuchProcess:
                    pass
                pid, status, child = os.wait4(proc.pid, os.WNOHANG)
                if pid:
                    proc.returncode = os.waitstatus_to_exitcode(status)
                    if proc.returncode:
                        raise RuntimeError(f"worker {pid} exit {proc.returncode}")
                    usage.append(dict(indices=[i for i, _ in batch], user=child.ru_utime,
                                      system=child.ru_stime, maxrss_bytes=child.ru_maxrss))
            samples.append(rss)
            if any(proc.returncode is None for proc, *_ in children):
                time.sleep(0.05)
        elapsed = time.perf_counter() - tic
        end = resource.getrusage(resource.RUSAGE_SELF)
        for _, _, path, batch in children:
            result = [json.loads(line) for line in path.read_text().splitlines()]
            assert [r["n"] for r in result] == [n for _, n in batch]
            rows.extend(result)
    du, ds = end.ru_utime - driver.ru_utime, end.ru_stime - driver.ru_stime
    user, system = sum(r["user"] for r in usage), sum(r["system"] for r in usage)
    return rows, dict(workers=len(children), wall_seconds=elapsed,
                      worker_user_seconds=user, worker_system_seconds=system,
                      worker_core_hours=(user + system) / 3600,
                      driver_user_seconds=du, driver_system_seconds=ds,
                      total_core_hours=(user + system + du + ds) / 3600,
                      per_child=sorted(usage, key=lambda r: r["indices"]),
                      sampled_combined_worker_peak_rss_bytes=max(samples),
                      rss_sample_count=len(samples), loadavg_before=load_before,
                      loadavg_after=os.getloadavg(),
                      per_input_solve_times=[dict(index=i, cpu=r["cpu_seconds"],
                                                  wall=r["wall_seconds"])
                                             for i, r in zip(INDICES, rows, strict=True)])


def main():
    if sys.platform != "darwin":
        raise RuntimeError("ru_maxrss uses bytes on macOS")
    frozen = json.loads((HERE / "paired-carry-elliptic-tensor-freeze.json").read_text())
    hashes = frozen["source_sha256"]
    for name, expected in hashes.items():
        assert sha((HERE / name).read_bytes()) == expected, name
    inputs = json.loads((HERE / "ordinary-critical-cross-slice-freeze.json").read_text())["rows"]
    batch = [(i, inputs[i][2]) for i in INDICES]
    previous_path = HERE / "paired-carry-elliptic-tensor-matched-hard.jsonl"
    stored = [json.loads(line) for line in previous_path.read_text().splitlines()]
    assert len(stored) == 28
    archived = [stored[i] for i in INDICES]
    assert [r["n"] for r in archived] == [n for _, n in batch]
    costs = [r["cpu_seconds"] for r in archived]
    prediction = sum(costs) / max(costs)
    started = datetime.now(timezone.utc).isoformat()
    serial, one = measure([batch])
    print(f"serial complete: {one['wall_seconds']:.3f} s", file=sys.stderr, flush=True)
    parallel, four = measure([[item] for item in batch])
    checks = []
    for i, a, b, c in zip(INDICES, serial, parallel, archived, strict=True):
        same = deterministic(a) == deterministic(b) == deterministic(c)
        assert same, f"output disagreement at index {i}"
        canon = json.dumps(deterministic(a), separators=(",", ":"), sort_keys=True).encode()
        checks.append(dict(index=i, bits=int(a["n"]).bit_length(), equal_to_each_other_and_archive=same,
                           canonical_sha256=sha(canon)))
    report = dict(started_utc=started, finished_utc=datetime.now(timezone.utc).isoformat(),
                  command=f"{sys.executable} {Path(__file__).name}", worker_threads=1,
                  host=platform.platform(), cpu=subprocess.check_output(
                      ["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip(),
                  logical_cpus=os.cpu_count(), ram_bytes=psutil.virtual_memory().total,
                  python=sys.version, python_flint=flint.__version__, flint=flint.__FLINT_VERSION__,
                  psutil=psutil.__version__, source_sha256=hashes,
                  archive_sha256=sha(previous_path.read_bytes()), original_rows=len(stored),
                  setup="Serial uses one fresh interpreter for all four decimal lines. Parallel uses four fresh interpreters, one line each. Serial completes before parallel starts. Each worker runs the normal benchmark main and sets flint.ctx.threads=1 before import. Workers receive only decimal inputs.",
                  timing="Wall and worker CPU include startup, imports, computation, stdout writes and exit. Driver wall ends at final reap, polled at 50 ms. Fixture validation, cross-run equality and receipt-writing are outside the interval. Shared host; load can vary.",
                  memory="wait4 ru_maxrss is each child's individual high-water RSS in bytes on macOS. Combined worker RSS is the largest sum in 50 ms samples, excludes driver and may double-count shared pages or miss a brief peak.",
                  equality="Full parsed outputs compared directly, including all slots and residues, after removing only top-level wall_seconds and cpu_seconds. Digests use sorted compact UTF-8 JSON.",
                  prediction="Prior same-control CPU sum divided by the slowest prior CPU: four independent equally fast cores, no launch overhead or contention.",
                  archived_cpu_seconds=costs, predicted_speedup=prediction,
                  serial=one, parallel=four, actual_speedup=one["wall_seconds"]/four["wall_seconds"],
                  controls=checks)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
